// D2Q9 格子ボルツマン法による Poseuille 流のドライバ
// ビルド・実行: cmake -S . -B build && cmake --build build && ./build/poseuille_2d

#include "poseuille_solver_2d.hpp"
#include "vtu_io.hpp"

#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

int main(int argc, char** argv) {
    int nx = 21;
    int ny = 21;
    double tau = 0.8;
    double gx = 1.0e-5;
    double gy = 0.0;
    int n_steps = 50000;
    int log_interval = 5000;
    int vtu_interval = 1000;

    if (argc >= 2) n_steps = std::stoi(argv[1]);
    if (argc >= 3) vtu_interval = std::stoi(argv[2]);

    lbm::PoseuilleSolver2D solver(nx, ny, tau, gx, gy);

    std::cout << "D2Q9 Poseuille LBM\n"
              << "  grid         : " << nx << " x " << ny << "\n"
              << "  tau          : " << tau << "  (nu = " << solver.nu() << ")\n"
              << "  body force   : (" << gx << ", " << gy << ")\n"
              << "  steps        : " << n_steps << "\n"
              << "  vtu interval : " << vtu_interval << "\n\n";

    // 実行ディレクトリではなく実行ファイルの位置を基準に出力先を決める。
    // 実行ファイルは <project_root>/build/poseuille_2d なので、
    // その親の親にあたる <project_root>/output/ に書き出す。
    const std::filesystem::path exe_path =
        std::filesystem::weakly_canonical(std::filesystem::path(argv[0]));
    const std::filesystem::path out_dir =
        exe_path.parent_path().parent_path() / "output";
    std::filesystem::create_directories(out_dir);

    // 前回ランの古いスナップショットが混ざらないよう、自前で書き出すファイルを掃除する
    // (`field_*.vtu` と `field.pvd` のみ対象。output/ 内の他のファイルには触らない)
    for (const auto& entry : std::filesystem::directory_iterator(out_dir)) {
        const auto fname = entry.path().filename().string();
        const auto ext = entry.path().extension().string();
        const bool is_snapshot = (ext == ".vtu") && (fname.rfind("field_", 0) == 0);
        const bool is_pvd = (fname == "field.pvd");
        if (is_snapshot || is_pvd) {
            std::filesystem::remove(entry.path());
        }
    }

    std::vector<std::pair<int, std::string>> snapshots;

    auto dump = [&](int step) {
        const std::string fname = lbm::snapshot_filename(step);
        solver.write_vtu_snapshot(step, (out_dir / fname).string());
        snapshots.emplace_back(step, fname);
    };

    dump(0);

    for (int t = 1; t <= n_steps; ++t) {
        solver.step();
        if (t % log_interval == 0 || t == 1) {
            std::cout << "step " << std::setw(7) << t
                      << "  centerline ux = "
                      << std::setprecision(6) << std::scientific
                      << solver.centerline_ux() << "\n";
        }
        if (vtu_interval > 0 && t % vtu_interval == 0) {
            dump(t);
        }
    }

    lbm::write_pvd(snapshots, (out_dir / "field.pvd").string());

    std::cout << "\nwrote " << snapshots.size() << " VTU snapshots to "
              << out_dir << "/\n"
              << "open " << (out_dir / "field.pvd").string()
              << " in ParaView to view the animation\n";

    return 0;
}
