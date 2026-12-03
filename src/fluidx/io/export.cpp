#include "fluidx/io/export.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace fx {
namespace {

std::string safe_name(std::string s) {
    for (char& c : s)
        if (!std::isalnum(static_cast<unsigned char>(c))) c = '_';
    return s;
}

double finite(double x) { return std::isfinite(x) ? x : 0.0; }

}  // namespace

void write_particles_csv(std::ostream& out, const ParticleView& p) {
    out << "x,y" << (p.dim == 3 ? ",z" : "");
    if (p.velocities) out << ",vx,vy" << (p.dim == 3 ? ",vz" : "");
    for (const Channel& c : p.scalars) out << ',' << safe_name(c.name);
    out << '\n' << std::setprecision(7);
    for (std::size_t i = 0; i < p.count; ++i) {
        for (int d = 0; d < p.dim; ++d)
            out << (d ? "," : "") << p.positions[i * static_cast<std::size_t>(p.dim) + static_cast<std::size_t>(d)];
        if (p.velocities)
            for (int d = 0; d < p.dim; ++d) out << ',' << p.velocities[i * static_cast<std::size_t>(p.dim) + static_cast<std::size_t>(d)];
        for (const Channel& c : p.scalars) out << ',' << finite(c.data[i]);
        out << '\n';
    }
}

void write_particles_vtk(std::ostream& out, const ParticleView& p) {
    out << "# vtk DataFile Version 3.0\nFluidX particles " << p.name << "\nASCII\nDATASET POLYDATA\nPOINTS " << p.count << " float\n";
    out << std::setprecision(7);
    for (std::size_t i = 0; i < p.count; ++i) {
        const Real* x = p.positions + i * static_cast<std::size_t>(p.dim);
        out << x[0] << ' ' << x[1] << ' ' << (p.dim == 3 ? x[2] : 0.0f) << '\n';
    }
    out << "VERTICES " << p.count << ' ' << 2 * p.count << '\n';
    for (std::size_t i = 0; i < p.count; ++i) out << "1 " << i << '\n';
    out << "POINT_DATA " << p.count << '\n';
    if (p.velocities) {
        out << "VECTORS velocity float\n";
        for (std::size_t i = 0; i < p.count; ++i) {
            const Real* v = p.velocities + i * static_cast<std::size_t>(p.dim);
            out << v[0] << ' ' << v[1] << ' ' << (p.dim == 3 ? v[2] : 0.0f) << '\n';
        }
    }
    for (const Channel& c : p.scalars) {
        out << "SCALARS " << safe_name(c.name) << " float 1\nLOOKUP_TABLE default\n";
        for (std::size_t i = 0; i < p.count; ++i) out << finite(c.data[i]) << '\n';
    }
}

void write_field_vtk(std::ostream& out, const FieldView& f) {
    std::size_t total =
        static_cast<std::size_t>(f.n[0]) * static_cast<std::size_t>(f.n[1]) * static_cast<std::size_t>(f.dim == 3 ? f.n[2] : 1);
    out << "# vtk DataFile Version 3.0\nFluidX field " << f.name << " [" << f.unit << "]\nASCII\nDATASET STRUCTURED_POINTS\n";
    out << "DIMENSIONS " << f.n[0] << ' ' << f.n[1] << ' ' << (f.dim == 3 ? f.n[2] : 1) << '\n';
    out << "ORIGIN " << f.origin[0] << ' ' << f.origin[1] << ' ' << (f.dim == 3 ? f.origin[2] : 0) << '\n';
    out << "SPACING " << f.h << ' ' << f.h << ' ' << f.h << '\n';
    out << "POINT_DATA " << total << "\nSCALARS " << safe_name(f.name) << " float 1\nLOOKUP_TABLE default\n" << std::setprecision(7);
    for (std::size_t i = 0; i < total; ++i) out << finite(f.data[i]) << '\n';
}

nlohmann::json diagnostics_json(const Diagnostics& d) {
    nlohmann::json j;
    j["time"] = d.time;
    j["dt"] = d.dt;
    j["substeps"] = d.substeps;
    for (const auto& [k, v] : d.values) j["values"][k] = finite(v);
    for (const auto& [k, v] : d.timings_ms) j["timings_ms"][k] = v;
    j["warnings"] = d.warnings;
    return j;
}

std::vector<std::string> export_frame(const Solver& s, const std::string& dir, int frame, const std::vector<std::string>& formats) {
    std::filesystem::create_directories(dir);
    std::vector<std::string> written;
    auto has = [&](const char* f) { return std::find(formats.begin(), formats.end(), f) != formats.end(); };
    std::ostringstream tag;
    tag << std::setw(5) << std::setfill('0') << frame;
    auto open = [&](const std::string& name) {
        std::string path = (std::filesystem::path(dir) / name).string();
        written.push_back(path);
        std::ofstream f(path);
        if (!f) throw std::runtime_error("cannot write " + name);
        return f;
    };
    auto close = [&](std::ofstream& f) {  // the final flush can fail (disk full)
        f.close();
        if (f.fail()) throw std::runtime_error("write failed: " + written.back());
    };
    for (const ParticleView& p : s.particles()) {
        if (p.name == "boundary") continue;
        if (has("csv")) {
            auto f = open(safe_name(p.name) + "_" + tag.str() + ".csv");
            write_particles_csv(f, p);
            close(f);
        }
        if (has("vtk")) {
            auto f = open(safe_name(p.name) + "_" + tag.str() + ".vtk");
            write_particles_vtk(f, p);
            close(f);
        }
    }
    for (const FieldView& fv : s.fields()) {
        if (has("vtk")) {
            auto f = open(safe_name(fv.name) + "_" + tag.str() + ".vtk");
            write_field_vtk(f, fv);
            close(f);
        }
    }
    if (has("json")) {
        auto f = open("diagnostics_" + tag.str() + ".json");
        f << diagnostics_json(s.diagnostics()).dump(2) << '\n';
        close(f);
    }
    return written;
}

void TimeSeries::add(const Diagnostics& d) {
    if (columns_.empty()) {
        columns_ = {"time [s]", "dt [s]", "substeps"};
        for (const auto& [k, v] : d.values) columns_.push_back(k);
        for (const auto& [k, v] : d.timings_ms) columns_.push_back(k + " [ms]");
    }
    std::vector<double> row(columns_.size(), std::nan(""));
    row[0] = d.time;
    row[1] = d.dt;
    row[2] = d.substeps;
    auto put = [&](const std::string& k, double v) {
        auto it = std::find(columns_.begin(), columns_.end(), k);
        if (it != columns_.end()) row[static_cast<std::size_t>(it - columns_.begin())] = v;
    };
    for (const auto& [k, v] : d.values) put(k, v);
    for (const auto& [k, v] : d.timings_ms) put(k + " [ms]", v);
    rows_.push_back(std::move(row));
}

void TimeSeries::write_csv(std::ostream& out) const {
    for (std::size_t c = 0; c < columns_.size(); ++c) out << (c ? "," : "") << '"' << columns_[c] << '"';
    out << '\n' << std::setprecision(9);
    for (const auto& r : rows_) {
        for (std::size_t c = 0; c < r.size(); ++c) {
            if (c) out << ',';
            if (std::isfinite(r[c])) out << r[c];
        }
        out << '\n';
    }
}

}  // namespace fx
