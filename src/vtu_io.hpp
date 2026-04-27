// VTU / ParaView 向け I/O ユーティリティ
#pragma once

#include <string>
#include <utility>
#include <vector>

namespace lbm {

// .pvd コレクションファイル。ParaView でこれを開くと時系列アニメーションとして再生される
void write_pvd(const std::vector<std::pair<int, std::string>>& entries,
               const std::string& path);

// `field_NNNNNN.vtu` 形式のスナップショットファイル名を生成
std::string snapshot_filename(int step);

} // namespace lbm
