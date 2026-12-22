# rebound++

# rebound++

**rebound++** は、天体力学向けN体シミュレーションエンジン [REBOUND](https://github.com) を **C++20** へ移植・再構築し、自作の **WinSock マルチスレッド HTTP サーバー** と **Three.js（WebGL）による 3D リアルタイム可視化フロントエンド** を統合した宇宙物理シミュレーターです。

従来の高精度な多体軌道計算（太陽系・連星・銀河系）に加え、一般相対性理論における **時空の歪み（重力井戸ヒートマップ）**、**連星からの重力波放射（四重極らせん波）**、そして **太陽消失時の実光速伝播（約8分で地球、約45分で木星へ到達する時空復元波）** をリアルタイムに観察・実験することができます。

## 主な特徴

* **C++20 演算エンジンと WebGL 描画の疎結合アーキテクチャ**
  * 物理演算（C++20）と 3D レンダリング（Three.js）を HTTP / JSON 通信で完全に分離。演算スレッドと描画スレッドを独立させることで、1,200天体規模の自己重力銀河シミュレーションでも滑らかな 60fps 描画を実現しています。
* **外部ファイル駆動（`.csv` + `.ini`）による高い実験性**
  * 再ビルドを行うことなく、コマンドライン引数で天体の初期配置（`.csv`）と積分器・刻み幅・グリッド解像度（`.ini`）を自由に組み合わせて実行できます。
* **複数の数値積分器と多粒子最適化への対応**
  * 15次適応刻み幅積分器（`IAS15`）による高精度な近接・連星計算から、シンプレクティック積分器（`Leapfrog` / `WHFast`）と重力ソフトニングを組み合わせた大規模銀河の自己重力計算まで、物理対象に応じたアルゴリズムの切り替えが可能です。
* **相対論的現象・重力場の直感的な 3D 可視化**
  * 天体の質量に応じた時空グリッドの Z 軸変形と頂点カラーヒートマップ（青 → シアン → 緑 → 黄 → 赤）により、目に見えない重力ポテンシャルや重力波の伝播を直感的に把握できます。

## License & Acknowledgments

* This project is a C++20 port and 3D visualization extension based on [REBOUND](https://github.com) by Hanno Rein et al., licensed under the **GNU General Public License v3.0 (GPL-3.0)**.
* Accordingly, **rebound++** is also distributed under the **GPL-3.0** license. See the `LICENSE` file for details.
* 3D rendering is powered by [Three.js](https://threejs.org) (MIT License).
