// D2Q9 LBM の汎用 2D ソルバ基底クラス
#pragma once

#include "d2q9.hpp"

#include <string>
#include <vector>

namespace lbm {

// =============================================================================
// Solver2D: D2Q9 LBM の汎用基底クラス
// =============================================================================
// 派生クラスでカスタマイズするポイント:
//   propagate()         境界条件 (純粋仮想 — 必ず実装する)
//   apply_forcing()     外力項 (デフォルト空 = 外力なし)
//   finalize_velocity() マクロ速度の最終形 (デフォルトは ρu = Σc·f を ρ で割るだけ)
//
class Solver2D {
public:
    Solver2D(int nx, int ny, double tau);
    virtual ~Solver2D() = default;

    // 1 タイムステップを進める (テンプレートメソッド)
    void step();

    int nx() const { return nx_; }
    int ny() const { return ny_; }
    double ux(int i, int j) const { return ux_[j * nx_ + i]; }
    double uy(int i, int j) const { return uy_[j * nx_ + i]; }
    double rho(int i, int j) const { return rho_[j * nx_ + i]; }
    double nu() const { return (tau_ - 0.5) / 3.0; }

    // 任意の y 断面 (j) の平均 ux
    double cross_section_ux(int j) const;

    // VTU (XML UnstructuredGrid) 形式で1スナップショットを出力
    void write_vtu_snapshot(int step, const std::string& path) const;

protected:
    // 平衡分布関数 f_eq(k; ρ, u)
    static double f_eq(int k, double rho, double ux, double uy);

    // 純粋な BGK 衝突: f ← f - (f - f_eq) / τ
    void collide();

    // 外力項を分布関数に加える(デフォルト: 何もしない)
    virtual void apply_forcing() {}

    // 並進ステップ(純粋仮想 — 派生クラスで境界条件を実装)
    virtual void propagate() = 0;

    // マクロ量 (rho, ux, uy) を分布関数の和から計算(3 パス分解版)
    void compute_macro();

    // 累算後の運動量 (ux_, uy_ に格納) を物理速度に変換するパス
    // デフォルトは単純な ρ での割り算。派生で半ステップ補正などを追加可能。
    virtual void finalize_velocity();

    int nx_;
    int ny_;
    double tau_;
    // 粒子分布関数: f_[(k * ny_ + j) * nx_ + i] は格子点 (i,j) において
    // 離散速度方向 k に運動する粒子の密度
    // f_new_ は並進ステップの作業バッファ
    std::vector<double> f_;
    std::vector<double> f_new_;
    std::vector<double> rho_;
    std::vector<double> ux_;
    std::vector<double> uy_;
};

} // namespace lbm
