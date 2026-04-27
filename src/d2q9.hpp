// D2Q9 格子の離散速度・重み係数の定義
#pragma once

#include <array>

namespace lbm {

constexpr int Q = 9;

// 離散速度ベクトル c_k = (cx[k], cy[k])
constexpr std::array<int, Q> cx = {0, 1, 0, -1, 0, 1, -1, -1, 1};
constexpr std::array<int, Q> cy = {0, 0, 1, 0, -1, 1, 1, -1, -1};

// バウンスバック用の反対方向インデックス: opp_dir[k] は方向 k の真逆を指す
constexpr std::array<int, Q> opp_dir = {0, 3, 4, 1, 2, 7, 8, 5, 6};

// 平衡分布の重み係数
constexpr std::array<double, Q> weights = {
    4.0 / 9.0,
    1.0 / 9.0,  1.0 / 9.0,  1.0 / 9.0,  1.0 / 9.0,
    1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0,
};

} // namespace lbm
