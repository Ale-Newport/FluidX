// Scientific exports: CSV / JSON for tables and diagnostics, legacy VTK for ParaView.
#pragma once

#include <ostream>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "fluidx/solver.hpp"

namespace fx {

void write_particles_csv(std::ostream& out, const ParticleView& p);
void write_particles_vtk(std::ostream& out, const ParticleView& p);  // POLYDATA, ASCII
void write_field_vtk(std::ostream& out, const FieldView& f);         // STRUCTURED_POINTS, ASCII
nlohmann::json diagnostics_json(const Diagnostics& d);

// Writes every particle set and field of the solver into `dir` as <name>_<frame>.<ext>.
// formats: any of "csv", "vtk", "json". Returns the files written.
std::vector<std::string> export_frame(const Solver& s, const std::string& dir, int frame, const std::vector<std::string>& formats);

// Accumulates diagnostics over time and writes them as one CSV table.
class TimeSeries {
public:
    void add(const Diagnostics& d);
    void write_csv(std::ostream& out) const;
    const std::vector<std::string>& columns() const { return columns_; }
    const std::vector<std::vector<double>>& rows() const { return rows_; }
    void clear() {
        columns_.clear();
        rows_.clear();
    }

private:
    std::vector<std::string> columns_;
    std::vector<std::vector<double>> rows_;
};

}  // namespace fx
