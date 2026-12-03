// Lattice Boltzmann wind tunnel: D2Q9 / D3Q19, regularized BGK collision with Guo body forcing and an optional
// Smagorinsky subgrid model, interpolated (Bouzidi) bounce-back on obstacles, moving-wall velocity inlet, constant-pressure
// outlet, free-slip / no-slip / periodic side walls. Forces on obstacles by momentum exchange give drag and
// lift coefficients; the Strouhal number comes from the lift signal. Equations: docs/SOLVERS.md#lbm.
//
// Populations are stored shifted (f - w) in single precision, which keeps the small deviations from rest
// accurate (the same trick FluidX3D uses, here written independently).
#include <chrono>
#include <numbers>

#include "fluidx/solvers/lbm.hpp"
#include "fluidx/solvers/mac_grid.hpp"
#include "fluidx/solvers/solvers.hpp"

namespace fx {

namespace {

using Clock = std::chrono::steady_clock;
double ms_since(Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); }

template <int D>
class LbmSolver final : public Solver {
public:
    using L = Lattice<D>;
    static constexpr int Q = L::Q;

    LbmSolver(const SceneSetup& s, std::unique_ptr<LbmKernels<D>> gpu) : objs_(s, "LBM"), gpu_(std::move(gpu)) {
        dx_ = s.resolution;
        lo_ = s.lo<D>();
        IVec<D> n;
        for (int d = 0; d < D; ++d) n[d] = std::max(4, static_cast<int>(std::lround((s.domain_max[d] - s.domain_min[d]) / dx_)));
        Vec<D> org = lo_;
        for (int d = 0; d < D; ++d) org[d] += dx_ / 2;
        speed_.resize(n, dx_, org);
        lat_.n = n;
        lat_.cells = speed_.size();
        if (lat_.cells * Q * 2 > kMaxGridSamples * 4) throw std::invalid_argument("LBM lattice too large for the domain");

        const Material& air = find_material(objs_.fluids.empty() ? "air" : objs_.fluids.front().material);
        rho_phys_ = air.density;
        nu_ = s.param("viscosity", air.viscosity / air.density);
        inflow_ = s.param("inflow", 10.0);
        profile_ = static_cast<int>(s.param("inflow_profile", 0));
        lat_.boundary_x = static_cast<int>(s.param("boundary_x", 0));
        lat_.walls = static_cast<int>(s.param("walls", 0));
        smagorinsky_ = s.param("smagorinsky", 0.1);
        ref_length_ = s.param("reference_length", 0.0);
        ref_area_ = s.param("reference_area", 0.0);
        reference_body_ = static_cast<int>(s.param("reference_body", 0));
        double u_lat = std::clamp(s.param("lattice_velocity", 0.1), 0.01, 0.3);
        if (!(nu_ > 0)) throw std::invalid_argument("viscosity must be positive");
        if (lat_.boundary_x < 0 || lat_.boundary_x > 1 || lat_.walls < 0 || lat_.walls > 2)
            throw std::invalid_argument("boundary_x must be 0 (tunnel) or 1 (periodic); walls 0 (slip), 1 (no-slip) or 2 (periodic)");

        // Time step from the fastest prescribed velocity: it moves `lattice_velocity` cells per step (Mach ~ 0.17).
        double peak = std::abs(inflow_) * (profile_ == 1 ? std::pow(1.5, D - 1) : 1.0);
        for (const Vec3& v : objs_.solid_velocity) peak = std::max(peak, static_cast<double>(length(v)));
        peak = s.param("reference_velocity", peak);
        if (!(peak > 0)) throw std::invalid_argument("LBM needs a velocity scale: set 'inflow', a moving wall or 'reference_velocity'");
        dt_ = u_lat * dx_ / peak;
        lat_.tau0 = 0.5 + 3 * nu_ * dt_ / (dx_ * dx_);
        lat_.smagorinsky = smagorinsky_;
        if (lat_.boundary_x == 0) lat_.sponge = std::min(n[0] / 4, std::max(8, n[0] / 10));
        lat_.inflow = inflow_ * dt_ / dx_;
        Vec<D> g = s.g<D>();
        for (int d = 0; d < D; ++d) lat_.force[d] = g[d] * dt_ * dt_ / dx_;  // lattice acceleration (force density / rho)
        if (lat_.tau0 < 0.505 && smagorinsky_ <= 0)
            warnings_.push_back("relaxation time " + std::to_string(lat_.tau0) +
                                " is close to 0.5: unstable without a subgrid model; raise resolution or 'smagorinsky'");
        if (lat_.tau0 > 2)
            warnings_.push_back("relaxation time " + std::to_string(lat_.tau0) +
                                " is large: bounce-back walls drift from their true position; raise 'lattice_velocity' or coarsen");

        rasterize();
        // Inlet velocity per transverse row (parabolic profile has mean = inflow, like Schafer & Turek 1996).
        lat_.inlet.assign(lat_.cells / static_cast<std::size_t>(n[0]), lat_.inflow);
        if (profile_ == 1) {
            for (std::size_t r = 0; r < lat_.inlet.size(); ++r) {
                std::size_t rem = r;
                double shape = 1;
                for (int d = 1; d < D; ++d) {
                    double sdim = (static_cast<double>(rem % static_cast<std::size_t>(n[d])) + 0.5) / n[d];
                    rem /= static_cast<std::size_t>(n[d]);
                    shape *= 6 * sdim * (1 - sdim);
                }
                lat_.inlet[r] = lat_.inflow * shape;
            }
        }
        // Initial state: equilibrium at rest density with the inlet velocity everywhere in the fluid.
        f_.assign(lat_.cells * Q, 0);
        f_in_.assign(lat_.cells * Q, 0);
        rho_.assign(lat_.cells, 1);
        u_.assign(lat_.cells * D, 0);
        dye_.assign(lat_.cells, 0);
        dye_next_.assign(lat_.cells, 0);
        for (std::size_t i = 0; i < lat_.cells; ++i) {
            Vec<D> u{};
            if (!lat_.solid[i]) u[0] = static_cast<Real>(lat_.inlet[i / static_cast<std::size_t>(n[0])]);
            if (lat_.boundary_x == 1 && s.param("inflow", 0.0) == 0) u = Vec<D>{};
            for (int q = 0; q < Q; ++q) f_[q * lat_.cells + i] = static_cast<float>(L::equilibrium(q, 1.0, u) - L::w[q]);
            for (int d = 0; d < D; ++d) u_[i * D + d] = u[d];
        }
        for (std::size_t i = 0; i < lat_.cells; ++i)
            for (const auto& e : objs_.emitters)
                if (!lat_.solid[i] && e.shape.sdf(speed_.position(speed_.coord(i))) < 0) {
                    emitter_cells_.push_back(static_cast<std::uint32_t>(i));
                    break;
                }
        if (!objs_.sinks.empty() || !objs_.heaters.empty() || !objs_.fuels.empty())
            warnings_.push_back("LBM ignores sinks, heaters and fuel; emitters inject passive dye");
        for (auto& w : objs_.warnings) warnings_.push_back(w);
        if (gpu_) gpu_->upload(lat_, links_, f_);
    }

    std::string method() const override {
        return std::string(D == 2 ? "Lattice Boltzmann D2Q9" : "Lattice Boltzmann D3Q19") + (gpu_ ? " (Metal)" : "");
    }
    int dim() const override { return D; }
    double time() const override { return static_cast<double>(steps_) * dt_; }

    void advance(double frame_dt) override {
        auto t0 = Clock::now();
        target_ += frame_dt;
        substeps_ = 0;
        while ((static_cast<double>(steps_) + 0.5) * dt_ <= target_) {
            if (cancelled()) break;
            int batch = 1;
            if (gpu_) {  // several steps per GPU submission; forces are sampled at the end of each batch
                batch = static_cast<int>(std::clamp<double>(std::floor(target_ / dt_ + 0.5) - static_cast<double>(steps_), 1, 16));
                gpu_->step(batch);
                gpu_->download_links(links_);
            } else {
                lbm_step_cpu(lat_, links_, f_, f_in_, rho_, u_);
            }
            steps_ += batch;
            substeps_ += batch;
            record_forces();
        }
        if (gpu_) gpu_->download_macroscopic(rho_, u_);
        double stream_ms = ms_since(t0);
        auto ts = Clock::now();
        if (!objs_.emitters.empty() && substeps_ > 0) advect_dye(substeps_);
        timings_ = {{"stream + collide", stream_ms}, {"dye", ms_since(ts)}, {"total", ms_since(t0)}};
    }

    Diagnostics diagnostics() const override {
        Diagnostics d;
        d.time = time();
        d.dt = dt_;
        d.substeps = substeps_;
        double mass = 0, umax = 0;
        std::size_t fluid = 0;
        for (std::size_t i = 0; i < lat_.cells; ++i) {
            if (lat_.solid[i]) continue;
            mass += rho_[i];
            ++fluid;
            double u2 = 0;
            for (int k = 0; k < D; ++k) u2 += static_cast<double>(u_[i * D + k]) * u_[i * D + k];
            umax = std::max(umax, std::sqrt(u2));
        }
        const double cell = std::pow(dx_, D), vel = dx_ / dt_;
        d.values = {{"mass [kg]", mass * rho_phys_ * cell},
                    {"mass change [%]", 100 * (mass / static_cast<double>(std::max<std::size_t>(fluid, 1)) - 1)},
                    {"max speed [m/s]", umax * vel},
                    {"lattice Mach number", umax * std::sqrt(3.0)},
                    {"relaxation time tau", lat_.tau0},
                    {"time step [s]", dt_}};
        double len = reference_length();
        if (inflow_ != 0) d.values.push_back({"Reynolds number", std::abs(inflow_) * len / nu_});
        if (!bodies_.empty()) {
            const Body& b = bodies_[static_cast<std::size_t>(std::clamp<int>(reference_body_, 0, static_cast<int>(bodies_.size()) - 1))];
            double q = 0.5 * rho_phys_ * inflow_ * inflow_ * reference_area();  // dynamic pressure x reference area
            double drag = b.force[0], lift = b.force[1];
            d.values.push_back({D == 2 ? "drag [N/m]" : "drag [N]", drag});
            d.values.push_back({D == 2 ? "lift [N/m]" : "lift [N]", lift});
            if (q > 0) {
                d.values.push_back({"drag coefficient", drag / q});
                d.values.push_back({"lift coefficient", lift / q});
                auto [mean_cd, mean_cl, st] = shedding(q, len);
                d.values.push_back({"mean drag coefficient", mean_cd});
                d.values.push_back({"mean lift coefficient", mean_cl});
                d.values.push_back({"Strouhal number", st});
            }
            for (std::size_t k = 0; k < bodies_.size(); ++k)
                if (static_cast<int>(k) != reference_body_)
                    d.values.push_back({"drag on " + bodies_[k].name + " [N]", bodies_[k].force[0]});
        }
        d.timings_ms = timings_;
        d.warnings = warnings_;
        if (umax * std::sqrt(3.0) > 0.4)
            d.warnings.push_back("lattice Mach number above 0.4: compressibility errors; lower 'lattice_velocity'");
        if (!std::isfinite(mass)) d.warnings.push_back("simulation diverged (non-finite density)");
        return d;
    }

    std::vector<FieldView> fields() const override {
        const double vel = dx_ / dt_;
        f_pressure_ = speed_;
        f_vort_ = speed_;
        f_dye_ = speed_;
        f_solid_ = speed_;
        for (std::size_t i = 0; i < lat_.cells; ++i) {
            double u2 = 0;
            for (int k = 0; k < D; ++k) u2 += static_cast<double>(u_[i * D + k]) * u_[i * D + k];
            speed_[i] = lat_.solid[i] ? 0 : static_cast<Real>(std::sqrt(u2) * vel);
            f_pressure_[i] = lat_.solid[i] ? 0 : static_cast<Real>((rho_[i] - 1) / 3 * rho_phys_ * vel * vel);
            f_dye_[i] = dye_[i];
            f_solid_[i] = lat_.solid[i] ? 1 : 0;
        }
        // Vorticity (z component in 2D, magnitude in 3D) by central differences.
        for (std::size_t i = 0; i < lat_.cells; ++i) {
            IVec<D> c = speed_.coord(i);
            auto du = [&](int comp, int axis) {
                IVec<D> p = c, m = c;
                p[axis] = std::min(c[axis] + 1, lat_.n[axis] - 1);
                m[axis] = std::max(c[axis] - 1, 0);
                double span = (p[axis] - m[axis]) * dx_;
                return span > 0 ? (u_[speed_.index(p) * D + comp] - u_[speed_.index(m) * D + comp]) * vel / span : 0.0;
            };
            double w;
            if constexpr (D == 2) {
                w = du(1, 0) - du(0, 1);
            } else {
                double wx = du(2, 1) - du(1, 2), wy = du(0, 2) - du(2, 0), wz = du(1, 0) - du(0, 1);
                w = std::sqrt(wx * wx + wy * wy + wz * wz);
            }
            f_vort_[i] = lat_.solid[i] ? 0 : static_cast<Real>(w);
        }
        return {view("speed", "m/s", speed_), view("vorticity", "1/s", f_vort_), view("pressure", "Pa", f_pressure_),
                view("dye", "", f_dye_), view("solid", "", f_solid_)};
    }

    std::vector<Shape> solids() const override { return objs_.solids; }

    Vec3 velocity_at(const Vec3& p3) const override {
        Vec<D> p = to_d<D>(p3), u{};
        for (int k = 0; k < D; ++k) {
            Field<D>& comp = probe_;
            if (comp.size() != lat_.cells) comp = speed_;
            for (std::size_t i = 0; i < lat_.cells; ++i) comp[i] = u_[i * D + k];
            u[k] = comp.sample(p) * static_cast<Real>(dx_ / dt_);
        }
        return to3(u);
    }

    std::vector<ParamSpec> param_specs() const override {
        return {
            {"inflow", "Inflow speed", "m/s", "Mean velocity at the inlet (x = min); reference speed for coefficients", inflow_, -1000,
             1000, false},
            {"viscosity", "Kinematic viscosity", "m^2/s", "Air is 1.5e-5; sets the Reynolds number", nu_, 1e-7, 10, false},
            {"lattice_velocity", "Lattice velocity", "", "Cells per step at the peak speed (sets dt); Mach = sqrt(3) x this", 0.1, 0.01,
             0.3, false},
            {"smagorinsky", "Smagorinsky constant", "", "Subgrid turbulence model (0 = direct simulation)", smagorinsky_, 0, 0.3, true},
            {"inflow_profile", "Inflow profile", "", "0 uniform, 1 parabolic (channel flow)", static_cast<double>(profile_), 0, 1, false},
            {"boundary_x", "Streamwise boundary", "", "0 wind tunnel (inlet/outlet), 1 periodic", static_cast<double>(lat_.boundary_x), 0,
             1, false},
            {"walls", "Side walls", "", "0 free-slip, 1 no-slip, 2 periodic", static_cast<double>(lat_.walls), 0, 2, false},
            {"reference_area", "Reference area", "m^2", "3D only: area for Cd and Cl (0 = frontal area of the body)", ref_area_, 0, 1e8,
             true},
            {"reference_length", "Reference length", "m",
             "Length for Re and St, and for Cd, Cl in 2D (0 = body height across the flow; in 3D the equivalent diameter)", ref_length_, 0,
             1e4, true},
            {"reference_body", "Reference body", "", "Index of the obstacle the coefficients refer to",
             static_cast<double>(reference_body_), 0, 254, true}};
    }
    ParamResult set_param(const std::string& key, double value) override {
        for (const ParamSpec& p : param_specs()) {
            if (p.key != key) continue;
            if (!(value >= p.min && value <= p.max)) return ParamResult::OutOfRange;
            if (!p.live) return ParamResult::NeedsRestart;
            if (key == "smagorinsky") lat_.smagorinsky = smagorinsky_ = value;
            if (key == "reference_length") ref_length_ = value;
            if (key == "reference_area") ref_area_ = value;
            if (key == "reference_body") reference_body_ = static_cast<int>(value);
            if (gpu_) gpu_->set_smagorinsky(lat_.smagorinsky);
            return ParamResult::Applied;
        }
        return ParamResult::Unknown;
    }

    void serialize(StateIO& io) override {
        if (gpu_ && !io.loading()) gpu_->download(f_);
        io.io(steps_);
        io.io(target_);
        io.io(f_);
        io.io(rho_);
        io.io(u_);
        io.io(dye_);
        io.io(history_);
        if (io.loading()) {
            if (f_.size() != lat_.cells * Q || rho_.size() != lat_.cells || u_.size() != lat_.cells * D || dye_.size() != lat_.cells)
                throw std::runtime_error("checkpoint does not match the scene");
            if (gpu_) gpu_->upload(lat_, links_, f_);
        }
    }

private:
    struct Body {
        std::string name;
        Vec3 force{};  // physical units (N, or N/m in 2D)
        double projected = 0;
    };

    GridObjects<D> objs_;
    std::unique_ptr<LbmKernels<D>> gpu_;
    LatticeSetup<D> lat_;
    std::vector<WallLink> links_;
    std::vector<Body> bodies_;
    std::vector<float> f_, f_in_;
    std::vector<float> rho_, u_;
    std::vector<Real> dye_, dye_next_;
    struct Sample {
        double t, lift, drag;  // reference body
    };
    std::vector<Sample> history_;
    mutable Field<D> speed_, f_pressure_, f_vort_, f_dye_, f_solid_, probe_;
    Vec<D> lo_{};
    Real dx_ = 0;
    double dt_ = 0, nu_ = 0, rho_phys_ = 1.2, inflow_ = 0, smagorinsky_ = 0, ref_length_ = 0, ref_area_ = 0, target_ = 0;
    int profile_ = 0, reference_body_ = 0, substeps_ = 0;
    std::int64_t steps_ = 0;
    std::vector<std::pair<std::string, double>> timings_;
    std::vector<std::string> warnings_;

    FieldView view(const char* name, const char* unit, const Field<D>& f) const {
        FieldView v;
        v.name = name;
        v.unit = unit;
        v.dim = D;
        for (int d = 0; d < D; ++d) {
            v.n[d] = f.n[d];
            v.origin[d] = f.origin[d];
        }
        v.h = f.h;
        v.data = f.data.data();
        return v;
    }

    // Marks solid cells and builds the wall links: for each fluid cell and each direction whose upstream
    // neighbour is solid, the fraction q of the link that lies in the fluid (Bouzidi et al. 2001).
    void rasterize() {
        lat_.solid.assign(lat_.cells, 0);
        bodies_.clear();
        for (std::size_t k = 0; k < objs_.solids.size(); ++k) {
            std::string name = "obstacle " + std::to_string(k);
            bodies_.push_back({name, {}, 0});
        }
        if (objs_.solids.size() > 254) throw std::invalid_argument("LBM supports at most 254 obstacles");
        parallel_for(0, lat_.cells, [&](std::size_t i) {
            Vec<D> p = speed_.position(speed_.coord(i));
            for (std::size_t k = 0; k < objs_.solids.size(); ++k)
                if (objs_.solids[k].sdf(p) < 0) {
                    lat_.solid[i] = static_cast<std::uint8_t>(k + 1);
                    break;
                }
        });
        // Projected extent across the flow (for the reference length / area).
        for (std::size_t k = 0; k < bodies_.size(); ++k) {
            std::vector<std::uint8_t> row(lat_.cells / static_cast<std::size_t>(lat_.n[0]), 0);
            for (std::size_t i = 0; i < lat_.cells; ++i)
                if (lat_.solid[i] == k + 1) row[i / static_cast<std::size_t>(lat_.n[0])] = 1;
            double count = 0;
            for (auto r : row) count += r;
            bodies_[k].projected = count * std::pow(dx_, D - 1);
        }
        links_.clear();
        for (std::size_t i = 0; i < lat_.cells; ++i) {
            if (lat_.solid[i]) continue;
            IVec<D> c = speed_.coord(i);
            for (int q = 1; q < Q; ++q) {
                IVec<D> src = c;
                bool inside = true;
                for (int d = 0; d < D; ++d) inside &= wrap(src[d] -= L::c[q][d], d);
                if (!inside) continue;
                std::size_t j = speed_.index(src);
                std::uint8_t owner = lat_.solid[j];
                if (!owner) continue;
                const Shape& sh = objs_.solids[owner - 1u];
                Vec<D> a = speed_.position(c), b = speed_.position(src);
                // Bisection for the wall crossing along the link a -> b.
                Real t0 = 0, t1 = 1;
                for (int it = 0; it < 16; ++it) {
                    Real tm = (t0 + t1) / 2;
                    (sh.sdf(a + (b - a) * tm) < 0 ? t1 : t0) = tm;
                }
                WallLink l;
                l.cell = static_cast<std::uint32_t>(i);
                l.q = static_cast<std::uint8_t>(q);
                l.owner = owner;
                l.qw = std::clamp((t0 + t1) / 2, Real(1e-3), Real(1));
                Vec3 uw = objs_.solid_velocity[owner - 1u];
                for (int d = 0; d < D; ++d) l.wall_u[d] = static_cast<float>(uw[d] * dt_ / dx_);
                IVec<D> behind = c;
                bool ok = true;
                for (int d = 0; d < D; ++d) ok &= wrap(behind[d] += L::c[q][d], d);
                l.behind = ok && !lat_.solid[speed_.index(behind)] ? static_cast<std::int64_t>(speed_.index(behind)) : -1;
                links_.push_back(l);
            }
        }
    }

    // Maps a lattice coordinate into the domain along periodic axes; false if it lies outside a non-periodic one.
    bool wrap(int& x, int d) const {
        if (x >= 0 && x < lat_.n[d]) return true;
        if ((d == 0 && lat_.boundary_x == 1) || (d > 0 && lat_.walls == 2)) {
            x = (x + lat_.n[d]) % lat_.n[d];
            return true;
        }
        return false;
    }

    double reference_length() const {
        if (ref_length_ > 0) return ref_length_;
        if (bodies_.empty()) return dx_ * lat_.n[1];
        const Body& b = bodies_[static_cast<std::size_t>(std::clamp<int>(reference_body_, 0, static_cast<int>(bodies_.size()) - 1))];
        return D == 2 ? b.projected : std::sqrt(4 * b.projected / std::numbers::pi);  // equivalent diameter in 3D
    }
    // Area that multiplies the dynamic pressure in Cd and Cl: the reference length in 2D (per unit span).
    double reference_area() const {
        if constexpr (D == 2) {
            return reference_length();
        } else {
            if (ref_area_ > 0) return ref_area_;
            if (bodies_.empty()) return reference_length() * reference_length();
            return bodies_[static_cast<std::size_t>(std::clamp<int>(reference_body_, 0, static_cast<int>(bodies_.size()) - 1))].projected;
        }
    }

    void record_forces() {
        const double scale = rho_phys_ * std::pow(dx_, D + 1) / (dt_ * dt_);  // lattice momentum per step -> N
        for (auto& b : bodies_) b.force = Vec3{};
        for (const WallLink& l : links_)  // serial sum: deterministic
            for (int d = 0; d < D; ++d) bodies_[l.owner - 1u].force[d] += static_cast<Real>(l.momentum[d] * scale);
        if (!bodies_.empty()) {
            const Body& b = bodies_[static_cast<std::size_t>(std::clamp<int>(reference_body_, 0, static_cast<int>(bodies_.size()) - 1))];
            history_.push_back({time(), b.force[1], b.force[0]});
            if (history_.size() > 400000) history_.erase(history_.begin(), history_.begin() + 200000);
        }
    }

    // Mean drag and lift coefficients over the second half of the record, and the Strouhal number from the
    // dominant frequency of the lift there (Hann-windowed DFT scan; 0 until three periods are recorded).
    std::tuple<double, double, double> shedding(double q, double len) const {
        if (history_.size() < 64)
            return {history_.empty() ? 0 : history_.back().drag / q, history_.empty() ? 0 : history_.back().lift / q, 0};
        const std::size_t half = history_.size() / 2, n = history_.size() - half;
        double mean_lift = 0, mean_drag = 0;
        for (std::size_t i = half; i < history_.size(); ++i) {
            mean_lift += history_[i].lift;
            mean_drag += history_[i].drag;
        }
        mean_lift /= static_cast<double>(n);
        mean_drag /= static_cast<double>(n);
        // Block-average to at most 2048 samples (steps are uniform in time).
        const std::size_t block = (n + 2047) / 2048, m = n / block;
        std::vector<double> x(m);
        double rms = 0;
        for (std::size_t k = 0; k < m; ++k) {
            for (std::size_t b = 0; b < block; ++b) x[k] += history_[half + k * block + b].lift - mean_lift;
            x[k] /= static_cast<double>(block);
            rms += x[k] * x[k];
            x[k] *= 0.5 - 0.5 * std::cos(2 * std::numbers::pi * static_cast<double>(k) / static_cast<double>(m - 1));
        }
        rms = std::sqrt(rms / static_cast<double>(m));
        const double T = history_.back().t - history_[half].t, ts = T / static_cast<double>(m);
        if (!(T > 0) || rms / q < 1e-3) return {mean_drag / q, mean_lift / q, 0};
        double best = 0, fbest = 0;
        const double fmax = std::min(0.5 / ts, 3 * std::abs(inflow_) / len);  // St up to 3
        for (double f = 3 / T; f <= fmax; f += 0.25 / T) {
            double re = 0, im = 0;
            for (std::size_t k = 0; k < m; ++k) {
                double ph = 2 * std::numbers::pi * f * ts * static_cast<double>(k);
                re += x[k] * std::cos(ph);
                im -= x[k] * std::sin(ph);
            }
            if (re * re + im * im > best) {
                best = re * re + im * im;
                fbest = f;
            }
        }
        return {mean_drag / q, mean_lift / q, fbest * len / std::abs(inflow_)};
    }

    // Passive dye, once per frame: emitters hold it at 1; semi-Lagrangian advection over `steps` lattice steps
    // (unconditionally stable, so one backtrace per frame is enough for visualisation).
    // Sub-steps keep each backtrace under one cell so the streaks stay continuous.
    void advect_dye(int steps) {
        double umax = 0;
        for (float v : u_) umax = std::max(umax, static_cast<double>(std::abs(v)));
        const int sub = std::clamp(static_cast<int>(std::ceil(umax * steps)), 1, 32);
        const Real back = dx_ * static_cast<Real>(steps) / static_cast<Real>(sub);
        Field<D>& src = probe_;
        if (src.size() != lat_.cells) src = speed_;
        for (int k = 0; k < sub; ++k) {
            for (std::uint32_t i : emitter_cells_) dye_[i] = 1;
            std::copy(dye_.begin(), dye_.end(), src.data.begin());
            parallel_for(0, lat_.cells, [&](std::size_t i) {
                if (lat_.solid[i]) {
                    dye_next_[i] = 0;
                    return;
                }
                Vec<D> p = speed_.position(speed_.coord(i));
                for (int d = 0; d < D; ++d) p[d] -= u_[i * D + d] * back;
                dye_next_[i] = src.sample(p);
            });
            std::swap(dye_, dye_next_);
        }
    }
    std::vector<std::uint32_t> emitter_cells_;
};

}  // namespace

template <int D>
void lbm_step_cpu(const LatticeSetup<D>& lat, std::vector<WallLink>& links, std::vector<float>& f, std::vector<float>& f_in,
                  std::vector<float>& rho, std::vector<float>& u) {
    using L = Lattice<D>;
    constexpr int Q = L::Q;
    const std::size_t N = lat.cells;
    std::array<std::size_t, D> stride;
    stride[0] = 1;
    for (int d = 1; d < D; ++d) stride[d] = stride[d - 1] * static_cast<std::size_t>(lat.n[d - 1]);
    // Mirror of direction q in axis d (free-slip walls).
    static const auto mirror = [] {
        std::array<std::array<int, Q>, D> m{};
        for (int d = 0; d < D; ++d)
            for (int q = 0; q < Q; ++q)
                for (int r = 0; r < Q; ++r) {
                    bool same = true;
                    for (int k = 0; k < D; ++k) same &= L::c[r][k] == (k == d ? -L::c[q][k] : L::c[q][k]);
                    if (same) m[d][q] = r;
                }
        return m;
    }();

    // 1) Pull streaming with domain boundaries; links into solids get plain bounce-back here.
    parallel_for(0, N, [&](std::size_t i) {
        if (lat.solid[i]) return;
        IVec<D> c;
        std::size_t rem = i;
        for (int d = 0; d < D; ++d) {
            c[d] = static_cast<int>(rem % static_cast<std::size_t>(lat.n[d]));
            rem /= static_cast<std::size_t>(lat.n[d]);
        }
        for (int q = 0; q < Q; ++q) {
            int qs = q;
            IVec<D> s;
            bool done = false;
            for (int d = 0; d < D && !done; ++d) {
                s[d] = c[d] - L::c[q][d];
                if (s[d] >= 0 && s[d] < lat.n[d]) continue;
                if (d == 0) {
                    if (lat.boundary_x == 1) {
                        s[0] = (s[0] + lat.n[0]) % lat.n[0];
                    } else if (s[0] < 0) {  // velocity inlet: bounce-back from a wall at x = 0 moving with the inflow
                        double uin = lat.inlet[i / static_cast<std::size_t>(lat.n[0])];
                        f_in[q * N + i] = static_cast<float>(f[L::opp[q] * N + i] + 6 * L::w[q] * L::c[q][0] * uin);
                        done = true;
                    } else {  // pressure outlet: equilibrium at rest density with the local velocity
                        Vec<D> uo;
                        for (int k = 0; k < D; ++k) uo[k] = u[i * D + k];
                        f_in[q * N + i] = static_cast<float>(L::equilibrium(q, 1.0, uo) - L::w[q]);
                        done = true;
                    }
                } else if (lat.walls == 2) {
                    s[d] = (s[d] + lat.n[d]) % lat.n[d];
                } else if (lat.walls == 1) {
                    f_in[q * N + i] = f[L::opp[q] * N + i];
                    done = true;
                } else {
                    qs = mirror[d][qs];
                    s[d] = c[d];
                }
            }
            if (done) continue;
            std::size_t j = 0;
            for (int d = 0; d < D; ++d) j += static_cast<std::size_t>(s[d]) * stride[d];
            f_in[q * N + i] = lat.solid[j] ? f[L::opp[q] * N + i] : f[qs * N + j];
        }
    });
    // 2) Interpolated bounce-back (Bouzidi, Firdaouss & Lallemand 2001) and momentum exchange.
    parallel_for(0, links.size(), [&](std::size_t k) {
        WallLink& l = links[k];
        const int q = l.q, qb = L::opp[q];
        const std::size_t i = l.cell;
        double out = f[qb * N + i] + L::w[qb];  // post-collision population heading into the wall
        double fq;
        if (l.qw < 0.5f) {
            fq = l.behind >= 0 ? 2 * l.qw * out + (1 - 2 * l.qw) * (f[qb * N + static_cast<std::size_t>(l.behind)] + L::w[qb]) : out;
        } else {
            fq = out / (2 * l.qw) + (2 * l.qw - 1) / (2 * l.qw) * (f[q * N + i] + L::w[q]);
        }
        double cu = 0;
        for (int d = 0; d < D; ++d) cu += L::c[q][d] * static_cast<double>(l.wall_u[d]);
        fq += 6 * L::w[q] * cu;  // moving wall
        f_in[q * N + i] = static_cast<float>(fq - L::w[q]);
        for (int d = 0; d < D; ++d) l.momentum[d] = static_cast<float>(L::c[qb][d] * (out + fq));
    });
    // 3) Collision.
    parallel_for(0, N, [&](std::size_t i) {
        if (lat.solid[i]) return;
        double fi[Q], r = 1;
        Vec<D> j{};
        for (int q = 0; q < Q; ++q) {
            fi[q] = f_in[q * N + i];
            r += fi[q];
            for (int d = 0; d < D; ++d) j[d] += static_cast<Real>(L::c[q][d] * fi[q]);  // shifted weights carry no momentum
        }
        Vec<D> v;
        for (int d = 0; d < D; ++d) v[d] = static_cast<Real>(j[d] / r + lat.force[d] / 2);
        // Regularized BGK (Latt & Chopard 2006): the non-equilibrium part is replaced by its projection on the
        // second-order Hermite moments, Pi = sum c c (f - feq); this removes the ghost modes that make plain BGK
        // noisy and unstable as tau -> 1/2. Smagorinsky raises tau with |Pi| (Hou et al. 1996).
        // The first-order part (momentum, -F/2 under Guo's velocity shift) is kept so forcing stays exact.
        double feq[Q], pi[D][D] = {}, mom[D] = {};
        for (int q = 0; q < Q; ++q) {
            feq[q] = L::equilibrium(q, r, v) - L::w[q];
            for (int a = 0; a < D; ++a) {
                mom[a] += L::c[q][a] * (fi[q] - feq[q]);
                for (int b = 0; b < D; ++b) pi[a][b] += L::c[q][a] * L::c[q][b] * (fi[q] - feq[q]);
            }
        }
        double tau = lat.tau0;
        if (const int into = static_cast<int>(i % static_cast<std::size_t>(lat.n[0])) - (lat.n[0] - lat.sponge); into > 0) {
            double ramp = static_cast<double>(into) / lat.sponge;  // damps vortices before the outlet reflects them
            tau = std::max(tau, lat.tau0 + (1 - lat.tau0) * ramp * ramp);
        }
        if (lat.smagorinsky > 0) {
            double qn = 0;
            for (int a = 0; a < D; ++a)
                for (int b = 0; b < D; ++b) qn += pi[a][b] * pi[a][b];
            double cs2 = lat.smagorinsky * lat.smagorinsky;
            tau = 0.5 * (tau + std::sqrt(tau * tau + 18 * std::numbers::sqrt2 * cs2 * std::sqrt(qn) / r));
        }
        const double omega = 1 / tau;
        for (int q = 0; q < Q; ++q) {
            double cu = 0, fterm = 0, reg = 0;
            for (int d = 0; d < D; ++d) cu += L::c[q][d] * v[d];
            for (int d = 0; d < D; ++d) fterm += (3 * (L::c[q][d] - v[d]) + 9 * cu * L::c[q][d]) * lat.force[d] * r;
            for (int a = 0; a < D; ++a) {
                reg += 3 * L::c[q][a] * mom[a];
                for (int b = 0; b < D; ++b) reg += 4.5 * (L::c[q][a] * L::c[q][b] - (a == b ? 1.0 / 3 : 0.0)) * pi[a][b];
            }
            f[q * N + i] = static_cast<float>(feq[q] + (1 - omega) * L::w[q] * reg + (1 - omega / 2) * L::w[q] * fterm);
        }
        rho[i] = static_cast<float>(r);
        for (int d = 0; d < D; ++d) u[i * D + d] = v[d];
    });
}

template void lbm_step_cpu<2>(const LatticeSetup<2>&, std::vector<WallLink>&, std::vector<float>&, std::vector<float>&, std::vector<float>&,
                              std::vector<float>&);
template void lbm_step_cpu<3>(const LatticeSetup<3>&, std::vector<WallLink>&, std::vector<float>&, std::vector<float>&, std::vector<float>&,
                              std::vector<float>&);

#if !FLUIDX_HAS_METAL
template <int D>
std::unique_ptr<LbmKernels<D>> make_metal_lbm_kernels() {
    throw std::runtime_error("this build has no Metal backend (configure with -DFLUIDX_METAL=ON on macOS)");
}
template std::unique_ptr<LbmKernels<2>> make_metal_lbm_kernels<2>();
template std::unique_ptr<LbmKernels<3>> make_metal_lbm_kernels<3>();
#endif

std::unique_ptr<Solver> make_lbm(const SceneSetup& s) { return make_lbm(s, "cpu"); }

std::unique_ptr<Solver> make_lbm(const SceneSetup& s, const std::string& backend) {
    if (backend == "metal") {
        if (s.dim == 2) return std::make_unique<LbmSolver<2>>(s, make_metal_lbm_kernels<2>());
        if (s.dim == 3) return std::make_unique<LbmSolver<3>>(s, make_metal_lbm_kernels<3>());
    } else if (backend == "cpu") {
        if (s.dim == 2) return std::make_unique<LbmSolver<2>>(s, nullptr);
        if (s.dim == 3) return std::make_unique<LbmSolver<3>>(s, nullptr);
    } else {
        throw std::invalid_argument("backend '" + backend + "' is not available for method 'lbm' (cpu, metal)");
    }
    throw std::invalid_argument("dim must be 2 or 3");
}

}  // namespace fx
