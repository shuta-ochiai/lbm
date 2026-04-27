#include "solver_2d.hpp"

#include <cstddef>
#include <fstream>
#include <iomanip>

namespace lbm {

Solver2D::Solver2D(int nx, int ny, double tau)
    : nx_(nx), ny_(ny), tau_(tau),
      f_(static_cast<std::size_t>(Q) * nx * ny, 0.0),
      f_new_(static_cast<std::size_t>(Q) * nx * ny, 0.0),
      rho_(static_cast<std::size_t>(nx) * ny, 1.0),
      ux_(static_cast<std::size_t>(nx) * ny, 0.0),
      uy_(static_cast<std::size_t>(nx) * ny, 0.0) {
    // 初期条件: 平衡分布で初期化(初速ゼロ、密度 1)
    for (int k = 0; k < Q; ++k) {
        for (int j = 0; j < ny_; ++j) {
            for (int i = 0; i < nx_; ++i) {
                const std::size_t idx2d = j * nx_ + i;
                f_[(k * ny_ + j) * nx_ + i] =
                    f_eq(k, rho_[idx2d], ux_[idx2d], uy_[idx2d]);
            }
        }
    }
}

void Solver2D::step() {
    collide();
    apply_forcing();
    propagate();
    compute_macro();
}

double Solver2D::cross_section_ux(int j) const {
    double sum = 0.0;
    for (int i = 0; i < nx_; ++i) sum += ux(i, j);
    return sum / nx_;
}

void Solver2D::write_vtu_snapshot(int step, const std::string& path) const {
    // VTU (XML UnstructuredGrid) 形式。
    // 各格子セルを VTK_QUAD (cell type 9 — VTK 仕様の正式名) として明示的に書き出す。
    std::ofstream out(path);
    const std::size_t n_points = static_cast<std::size_t>(nx_) * ny_;
    const std::size_t n_cells  = static_cast<std::size_t>(nx_ - 1) * (ny_ - 1);

    out << "<?xml version=\"1.0\"?>\n";
    out << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    out << "  <UnstructuredGrid>\n";
    out << "    <Piece NumberOfPoints=\"" << n_points
        << "\" NumberOfCells=\"" << n_cells << "\">\n";

    out << std::setprecision(8) << std::scientific;

    // 点座標 (規則格子の節点を順番に並べる)
    out << "      <Points>\n";
    out << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (int j = 0; j < ny_; ++j) {
        for (int i = 0; i < nx_; ++i) {
            out << static_cast<double>(i) << " "
                << static_cast<double>(j) << " 0\n";
        }
    }
    out << "        </DataArray>\n";
    out << "      </Points>\n";

    // セル定義 (VTK_QUAD = 9、反時計回りに 4 点)
    out << "      <Cells>\n";

    out << "        <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
    for (int j = 0; j < ny_ - 1; ++j) {
        for (int i = 0; i < nx_ - 1; ++i) {
            const int p0 = j * nx_ + i;
            const int p1 = j * nx_ + (i + 1);
            const int p2 = (j + 1) * nx_ + (i + 1);
            const int p3 = (j + 1) * nx_ + i;
            out << p0 << " " << p1 << " " << p2 << " " << p3 << "\n";
        }
    }
    out << "        </DataArray>\n";

    out << "        <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
    for (std::size_t c = 1; c <= n_cells; ++c) {
        out << (c * 4) << "\n";
    }
    out << "        </DataArray>\n";

    out << "        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
    for (std::size_t c = 0; c < n_cells; ++c) {
        out << "9\n"; // VTK_QUAD
    }
    out << "        </DataArray>\n";

    out << "      </Cells>\n";

    // 点データ (rho, velocity)
    out << "      <PointData Scalars=\"rho\" Vectors=\"velocity\">\n";

    out << "        <DataArray type=\"Float64\" Name=\"rho\" format=\"ascii\">\n";
    for (int j = 0; j < ny_; ++j) {
        for (int i = 0; i < nx_; ++i) {
            out << rho(i, j) << "\n";
        }
    }
    out << "        </DataArray>\n";

    out << "        <DataArray type=\"Float64\" Name=\"velocity\""
        << " NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (int j = 0; j < ny_; ++j) {
        for (int i = 0; i < nx_; ++i) {
            out << ux(i, j) << " " << uy(i, j) << " 0\n";
        }
    }
    out << "        </DataArray>\n";

    out << "      </PointData>\n";
    out << "    </Piece>\n";
    out << "  </UnstructuredGrid>\n";
    out << "</VTKFile>\n";

    (void)step;
}

double Solver2D::f_eq(int k, double rho, double ux, double uy) {
    const double cu = cx[k] * ux + cy[k] * uy;
    const double u2 = ux * ux + uy * uy;
    return weights[k] * rho * (1.0 + 3.0 * cu + 4.5 * cu * cu - 1.5 * u2);
}

void Solver2D::collide() {
    // 純粋な BGK 衝突: f ← f - (f - f_eq) / τ
    // 外力は apply_forcing() で別途加算するので、ここでは素のマクロ速度で平衡分布を計算する
    for (int j = 0; j < ny_; ++j) {
        for (int i = 0; i < nx_; ++i) {
            const std::size_t idx2d = j * nx_ + i;
            const double rho = rho_[idx2d];
            const double ux = ux_[idx2d];
            const double uy = uy_[idx2d];
            for (int k = 0; k < Q; ++k) {
                const std::size_t idx3d = (k * ny_ + j) * nx_ + i;
                const double f_eq_k = f_eq(k, rho, ux, uy);
                f_[idx3d] -= (f_[idx3d] - f_eq_k) / tau_;
            }
        }
    }
}

void Solver2D::compute_macro() {
    // 分布関数 f_ の和からマクロ量 (rho, ux, uy) を計算
    // 3 パス分解版: ループを k → j → i に統一して f_ アクセスをストライド 1 にする

    // パス1: 累算用配列を 0 で初期化
    //   rho_ : 密度の累算
    //   ux_  : 運動量 x 成分 (mx = Σ_k c_x[k]*f_k) の累算用に一時利用
    //   uy_  : 運動量 y 成分 (my = Σ_k c_y[k]*f_k) の累算用に一時利用
    const std::size_t n2d = static_cast<std::size_t>(nx_) * ny_;
    for (std::size_t idx = 0; idx < n2d; ++idx) {
        rho_[idx] = 0.0;
        ux_[idx] = 0.0;
        uy_[idx] = 0.0;
    }

    // パス2: k → j → i で f_ を読みつつ累算(全アクセスがストライド 1)
    for (int k = 0; k < Q; ++k) {
        for (int j = 0; j < ny_; ++j) {
            for (int i = 0; i < nx_; ++i) {
                const std::size_t idx2d = j * nx_ + i;
                const double fk = f_[(k * ny_ + j) * nx_ + i];
                rho_[idx2d] += fk;
                ux_[idx2d]  += cx[k] * fk;
                uy_[idx2d]  += cy[k] * fk;
            }
        }
    }

    // パス3: 速度確定(派生で外力補正を加えられるよう仮想フックに委譲)
    finalize_velocity();
}

void Solver2D::finalize_velocity() {
    for (int j = 0; j < ny_; ++j) {
        for (int i = 0; i < nx_; ++i) {
            const std::size_t idx2d = j * nx_ + i;
            const double r = rho_[idx2d];
            ux_[idx2d] /= r;
            uy_[idx2d] /= r;
        }
    }
}

} // namespace lbm
