#include "poseuille_solver_2d.hpp"

#include <cstddef>
#include <utility>

namespace lbm {

PoseuilleSolver2D::PoseuilleSolver2D(int nx, int ny, double tau, double gx, double gy)
    : Solver2D(nx, ny, tau), gx_(gx), gy_(gy) {}

void PoseuilleSolver2D::propagate() {
    // プル方式の並進: x は周期境界、j=0 と j=NY-1 はハーフウェイ・バウンスバック
    for (int k = 0; k < Q; ++k) {
        for (int j = 0; j < ny_; ++j) {
            const int sj = j - cy[k];
            const bool wall = (sj < 0 || sj >= ny_);
            for (int i = 0; i < nx_; ++i) {
                if (wall) {
                    f_new_[(k * ny_ + j) * nx_ + i] = f_[(opp_dir[k] * ny_ + j) * nx_ + i];
                } else {
                    const int si = (i - cx[k] + nx_) % nx_;
                    f_new_[(k * ny_ + j) * nx_ + i] = f_[(k * ny_ + sj) * nx_ + si];
                }
            }
        }
    }
    std::swap(f_, f_new_);
}

void PoseuilleSolver2D::apply_forcing() {
    // Guo et al. (2002) の外力項を分布関数に加算:
    //   S_k = (1 - 1/(2τ)) * w_k * [ 3 (c_k - u) + 9 (c_k·u) c_k ] · F
    // (cs² = 1/3 なので 1/cs² = 3, 1/cs⁴ = 9)
    const double prefactor = 1.0 - 0.5 / tau_;
    for (int j = 0; j < ny_; ++j) {
        for (int i = 0; i < nx_; ++i) {
            const std::size_t idx2d = j * nx_ + i;
            const double ux = ux_[idx2d];
            const double uy = uy_[idx2d];
            for (int k = 0; k < Q; ++k) {
                const double cu = cx[k] * ux + cy[k] * uy;
                const double bracket_x = 3.0 * (cx[k] - ux) + 9.0 * cu * cx[k];
                const double bracket_y = 3.0 * (cy[k] - uy) + 9.0 * cu * cy[k];
                const double S_k = prefactor * weights[k] *
                                   (bracket_x * gx_ + bracket_y * gy_);
                f_[(k * ny_ + j) * nx_ + i] += S_k;
            }
        }
    }
}

void PoseuilleSolver2D::finalize_velocity() {
    // 半ステップ補正付きで物理速度を確定:
    //   ρu = Σ c_k f_k + dt/2 * F   (Guo の外力法、dt = 1)
    for (int j = 0; j < ny_; ++j) {
        for (int i = 0; i < nx_; ++i) {
            const std::size_t idx2d = j * nx_ + i;
            const double r = rho_[idx2d];
            ux_[idx2d] = (ux_[idx2d] + 0.5 * gx_) / r;
            uy_[idx2d] = (uy_[idx2d] + 0.5 * gy_) / r;
        }
    }
}

} // namespace lbm
