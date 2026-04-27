// 一様外力で駆動される 2D Poseuille 流ソルバ
#pragma once

#include "solver_2d.hpp"

namespace lbm {

// =============================================================================
// PoseuilleSolver2D: 一様外力で駆動される Poseuille 流
// =============================================================================
// 境界: j 方向はハーフウェイ・バウンスバック、x 方向は周期境界
// 外力: Guo et al. (2002) の方式
//
class PoseuilleSolver2D : public Solver2D {
public:
    PoseuilleSolver2D(int nx, int ny, double tau, double gx, double gy);

    // 中央断面 (j = ny/2) の平均流速。収束判定の目安に使用。
    double centerline_ux() const { return cross_section_ux(ny() / 2); }

    double gx() const { return gx_; }
    double gy() const { return gy_; }

protected:
    void propagate() override;
    void apply_forcing() override;
    void finalize_velocity() override;

private:
    double gx_;
    double gy_;
};

} // namespace lbm
