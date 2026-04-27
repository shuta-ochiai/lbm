#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "pyvista",
#     "numpy",
#     "imageio[ffmpeg]",
# ]
# ///
"""LBM 結果のアニメーション再生 / 動画保存 (PyVista)

uv で依存込み実行:
    uv run scripts/animate.py
    uv run scripts/animate.py --save anim.gif --fps 15
    uv run scripts/animate.py --save anim.mp4
    uv run scripts/animate.py --component Magnitude
    uv run scripts/animate.py --component Y          # y 成分(Couette 流など縦方向の流れ)
    uv run scripts/animate.py --no-loop              # 1 周で停止
    uv run scripts/animate.py --vectors              # 速度ベクトル(矢印)を重ねる
    uv run scripts/animate.py --vectors --vector-stride 2   # 2 点おきに矢印を間引く

依存はスクリプト先頭の PEP 723 インラインメタデータで宣言済み。
初回実行時に uv が自動で仮想環境を作って依存をインストールし、2 回目以降はキャッシュから即起動する。
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np
import pyvista as pv


PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_INPUT_DIR = PROJECT_ROOT / "output"


def step_from_filename(path: Path) -> int:
    """`field_005000.vtu` から `5000` を抽出"""
    return int(path.stem.split("_", 1)[-1])


def extract_scalar(mesh: pv.DataSet, component: str) -> np.ndarray:
    """指定された速度成分(または magnitude)を取り出す"""
    if component == "X":
        return mesh["velocity"][:, 0]
    if component == "Y":
        return mesh["velocity"][:, 1]
    return np.linalg.norm(mesh["velocity"], axis=1)


def main() -> None:
    parser = argparse.ArgumentParser(description="LBM 結果のアニメーション再生")
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_INPUT_DIR,
                        help="VTU ファイルが入ったディレクトリ")
    parser.add_argument("--pattern", default="field_*.vtu",
                        help="VTU ファイルのグロブパターン")
    parser.add_argument("--save", type=Path, default=None,
                        help=".mp4 / .mov / .gif として保存")
    parser.add_argument("--fps", type=int, default=15,
                        help="フレームレート")
    parser.add_argument("--component", choices=["X", "Y", "Magnitude"],
                        default="X", help="表示する速度成分")
    parser.add_argument("--cmap", default="coolwarm",
                        help="matplotlib カラーマップ名")
    parser.add_argument("--no-loop", action="store_true",
                        help="対話モードで 1 周だけ再生して停止")
    parser.add_argument("--vectors", action="store_true",
                        help="速度ベクトルを矢印で重ねて表示")
    parser.add_argument("--vector-scale", type=float, default=None,
                        help="矢印の長さスケール(既定: 0.7 / max|u|)")
    parser.add_argument("--vector-stride", type=int, default=1,
                        help="矢印を間引く間隔(1=全点、2=2点ごと、…)")
    args = parser.parse_args()

    files = sorted(args.input_dir.glob(args.pattern))
    if not files:
        raise SystemExit(f"No files matching {args.pattern} in {args.input_dir}")
    print(f"Found {len(files)} snapshots in {args.input_dir}")

    # 全タイムステップで共通のカラースケールを決める
    # (時間ごとに更新すると目盛が動いて見にくいので固定)
    vmin = float("inf")
    vmax = float("-inf")
    for f in files:
        scalar = extract_scalar(pv.read(f), args.component)
        vmin = min(vmin, float(scalar.min()))
        vmax = max(vmax, float(scalar.max()))
    print(f"Color range: [{vmin:.3e}, {vmax:.3e}]")

    # 初期フレームをセットアップ
    mesh = pv.read(files[0])
    mesh["scalar"] = extract_scalar(mesh, args.component)

    plotter = pv.Plotter(window_size=(900, 700))
    plotter.add_mesh(
        mesh,
        scalars="scalar",
        cmap=args.cmap,
        clim=[vmin, vmax],
        scalar_bar_args={
            "title": f"u_{args.component.lower()}" if args.component != "Magnitude" else "|u|",
            "fmt": "%.2e",
            # 右端に縦長バーで配置
            "vertical": True,
            "position_x": 0.88,
            "position_y": 0.15,
            "width": 0.08,
            "height": 0.7,
        },
    )
    # add_text(position="upper_left") は vtkCornerAnnotation を返す。
    # SetText のインデックスは LowerLeft=0 / LowerRight=1 / UpperLeft=2 / UpperRight=3。
    LABEL_CORNER_UPPER_LEFT = 2
    label = plotter.add_text(
        f"step = {step_from_filename(files[0])}",
        position="upper_left",
        font_size=12,
    )
    plotter.view_xy()         # 真上から見る (2D 流れに自然な視点)
    plotter.camera.zoom(1.3)

    # ベクトル表示用のスケール係数を決める
    # |u|_max が小さいと矢印が見えなくなるので、データから自動算出するのが既定
    vec_scale = args.vector_scale
    if args.vectors and vec_scale is None:
        u_max = max(
            float(np.linalg.norm(pv.read(f)["velocity"], axis=1).max())
            for f in files
        )
        # 矢印の最大長を 0.7 lattice unit に揃える
        vec_scale = 0.7 / u_max if u_max > 0 else 1.0
        print(f"Vector scale: {vec_scale:.2f} (auto)")

    glyph_actor: pv.Actor | None = None

    def advance(file: Path) -> None:
        """1 フレーム分メッシュ・ラベルを更新"""
        nonlocal glyph_actor
        new_mesh = pv.read(file)
        mesh["scalar"] = extract_scalar(new_mesh, args.component)
        label.SetText(LABEL_CORNER_UPPER_LEFT, f"step = {step_from_filename(file)}")

        if args.vectors:
            if glyph_actor is not None:
                plotter.remove_actor(glyph_actor, render=False)
            centers = np.asarray(new_mesh.points)
            vectors = np.asarray(new_mesh["velocity"])
            if args.vector_stride > 1:
                mask = (np.arange(len(centers)) % args.vector_stride) == 0
                centers = centers[mask]
                vectors = vectors[mask]
            # add_arrows は内部でフレッシュな PolyData を作るので、
            # UnstructuredGrid + glyph フィルタの set_active_scalars 問題を回避できる
            glyph_actor = plotter.add_arrows(
                centers, vectors, mag=vec_scale, color="black",
                show_scalar_bar=False,
            )

    # ---- 動画保存モード ----
    if args.save:
        suffix = args.save.suffix.lower()
        if suffix == ".gif":
            plotter.open_gif(str(args.save), fps=args.fps)
        elif suffix in (".mp4", ".mov"):
            plotter.open_movie(str(args.save), framerate=args.fps)
        else:
            raise SystemExit(f"Unsupported format: {suffix} (use .mp4 / .mov / .gif)")

        for f in files:
            advance(f)
            plotter.write_frame()
        plotter.close()
        print(f"Saved animation to {args.save}")
        return

    # ---- 対話再生モード ----
    plotter.show(auto_close=False, interactive_update=True)
    print("Animation running. Close the window or Ctrl+C to exit.")
    try:
        while True:
            for f in files:
                advance(f)
                plotter.update()
                time.sleep(1.0 / args.fps)
            if args.no_loop:
                break
    except (KeyboardInterrupt, RuntimeError):
        pass
    finally:
        plotter.close()


if __name__ == "__main__":
    main()
