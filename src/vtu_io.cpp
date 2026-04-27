#include "vtu_io.hpp"

#include <fstream>
#include <iomanip>
#include <sstream>

namespace lbm {

void write_pvd(const std::vector<std::pair<int, std::string>>& entries,
               const std::string& path) {
    std::ofstream out(path);
    out << "<?xml version=\"1.0\"?>\n";
    out << "<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    out << "  <Collection>\n";
    for (const auto& [step, file] : entries) {
        out << "    <DataSet timestep=\"" << step
            << "\" group=\"\" part=\"0\" file=\"" << file << "\"/>\n";
    }
    out << "  </Collection>\n";
    out << "</VTKFile>\n";
}

std::string snapshot_filename(int step) {
    std::ostringstream oss;
    oss << "field_" << std::setw(6) << std::setfill('0') << step << ".vtu";
    return oss.str();
}

} // namespace lbm
