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

## ビルドと実行方法

### 動作環境
* **OS**: Windows 10 / 11 (x64)
* **コンパイラ**: Microsoft Visual Studio 2022（C++20 標準対応）
* **ブラウザ**: Google Chrome / Microsoft Edge / Firefox（WebGL 対応ブラウザ）

### ビルド手順
1. Visual Studio でソリューションファイル（`.sln`）を開きます。
2. ビルド構成を **`Release` / `x64`** に設定し、ビルド（`Ctrl + Shift + B`）を実行します。
3. 実行ファイル（`.exe`）と同じ作業ディレクトリに、以下のリソースファイルを配置します。
   * フロントエンド描画用 HTML: `rebound.html`
   * 天体初期配置データ: 各種 `.csv` ファイル
   * シミュレーション設定: 各種 `.ini` ファイル
   * 惑星テクスチャ画像: `2k_sun.jpg`, `2k_earth_daymap.jpg` など（任意）

### 実行コマンド
コマンドライン引数として **第1引数に CSVファイル**、**第2引数に INIファイル** を指定して起動します（引数を省略した場合はデフォルトの `solar_system.csv` と `rebound.ini` を読み込みます）。起動すると自動的にブラウザで `http://localhost:1234/` が開きます。

```bash
# 1. 太陽系シミュレーション（全天体・時空の歪み）
rebound++.exe solar_system.csv solar_system.ini

# 2. 中性子星連星と周連星惑星（四重極らせん重力波）
rebound++.exe neutron_stars.csv binary.ini

# 3. ブラックホール連星（事象の地平面と深紅の重力井戸）
rebound++.exe black_holes.csv binary.ini

# 4. 天の川銀河（1,200星の自己重力 N体シミュレーション）
rebound++.exe galaxy.csv galaxy.ini

# 5. 太陽への核廃棄物投棄問題（減速率別の軌道比較）
rebound++.exe solar_disposal.csv solar_system.ini

# 6. 太陽消滅時の実光速伝播観察（1ステップ = 1分スロー設定）
rebound++.exe solar_system.csv slow_light.ini
```

---

## 操作方法（キーボード・マウス）

| 操作 / キー | 機能 |
| :--- | :--- |
| **左ドラッグ** | カメラの 3D 回転 |
| **右ドラッグ** | カメラの平行移動（パン） |
| **マウスホイール** | ズームイン / ズームアウト |
| **`0` 〜 `9` / 右上リストクリック** | 指定した天体にカメラを追従フォーカス |
| **`Z`** | 全体俯瞰視点（フリーカメラ）へリセット |
| **`P`** | シミュレーションの一時停止 / 再開 |
| **`C` / `Shift + C`** | 軌道線の表示切替 / 軌跡履歴のクリア |
| **`L`** | 天体名ラベルの表示切替 |
| **`G`** | 時空の歪み（重力井戸）グリッドの表示切替 |
| **`X`** | **太陽消滅実験**（太陽質量を `0` にし、時計を `0年 0日 0分` にリセットして光速伝播を開始） |
| **`Q`** | シミュレーションおよび HTTP サーバーの終了 |



## License & Acknowledgments

* This project is a C++20 port and 3D visualization extension based on [REBOUND](https://github.com) by Hanno Rein et al., licensed under the **GNU General Public License v3.0 (GPL-3.0)**.
* Accordingly, **rebound++** is also distributed under the **GPL-3.0** license. See the `LICENSE` file for details.
* 3D rendering is powered by [Three.js](https://threejs.org) (MIT License).
