# ocal: 有機半導体分子の orbital tail fraction（OTF）・participation ratio（PR）計算プログラム
[![Python](https://img.shields.io/badge/python-3.11%20or%20newer-blue)](https://www.python.org)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![PyPI](https://img.shields.io/pypi/v/yu-ocal)](https://pypi.org/project/yu-ocal/)
[![docs](https://img.shields.io/badge/docs-here-11419572)](https://matsui-lab-yamagata-univ.github.io/ocal/)

[English](https://github.com/matsui-lab-yamagata-univ/ocal/blob/main/README.md) / 日本語

# 概要
`ocal` は単分子の orbital tail fraction（OTF）と participation ratio（PR）を計算するツールです。分子構造または結晶構造（CIF）から Gaussian のインプットファイルを作成し、構造最適化とチェックポイントファイルの変換を行います。その後、fchk ファイルからフロンティア軌道 4 本（NLUMO, LUMO, HOMO, NHOMO）の OTF と PR を計算し、PR を分子体積 V で割った PR/V も出力します。`--cube` を付けると、可視化用に 4 本の軌道の cube ファイルも生成します。

OTF は、分子軌道が分子のファンデルワールス半径からどれだけ外にはみ出しているかを表す指標です。分子は互いにファンデルワールス (vdW) 半径程度までしか近づくことができないため、vdW半径外に分子軌道が広がっているほど、分子間の軌道の重なりの増大が期待できます。  
PR は体積の次元を持ち、軌道が実効的に占める体積（軌道がどれだけ広く非局在化しているか）を表します。PR を分子体積 V で割った無次元量 PR/V も出力します。  

<p align="center">
  <img src="https://raw.githubusercontent.com/matsui-lab-yamagata-univ/ocal/main/assets/OTF.gif" alt="orbital tail fraction（OTF）の概念図" width="400">
</p>

## 定義
OTF は、各原子のファンデルワールス半径より外側の領域で波動関数の絶対値の二乗を積分した値です。

```math
\mathrm{OTF} = \int_{\text{out of vdW}} |\psi(\mathbf{r})|^2 \, d\mathbf{r}
```

PR（単位 Å³）と PR/V は次のように定義されます。

```math
\mathrm{PR} = \frac{1}{\int |\psi(\mathbf{r})|^4 \, d\mathbf{r}},
\qquad
\mathrm{PR/V} = \frac{\mathrm{PR}}{V}
```

ここで、各記号は次の通りです。

- `ψ` は規格化された分子軌道（$`\int |\psi(\mathbf{r})|^2 \, d\mathbf{r} = 1`$）
- `V_vdW` は全原子のファンデルワールス球の和集合（すべての原子について、原子からの距離がその原子のファンデルワールス半径を超える点が外側）
- `V` は `V_vdW` の体積

OTF と PR は、どちらも fchk ファイルの軌道を使って積分します。再規格化は行いません。

### OTF の積分
各原子から多数の方向に線を延ばし、すべてのファンデルワールス球の外側にある区間を式で求めます。積分点は外側の区間だけに置くため、線上では球の表面の位置を正確に扱えます。

```math
\mathrm{OTF} = \sum_g w_g \, |\psi(\mathbf{r}_g)|^2
```

| 項目 | 設定 |
|------|------|
| 線の方向 | Lebedev。1 原子あたり 2354 方向 |
| 1 区間の点数 | 12 点（Gauss–Legendre） |
| 最も外側の区間 | 広がりの係数 2 Bohr で変換し、原子から 40 Bohr 以上の点は省く |
| 原子間の分割 | Becke 分割（PR と同じ） |

### PR の積分
PR は原子中心格子で積分します。`|ψ|⁴` は原子核の近くに鋭いピークを持ち、等間隔格子では捉えきれないためです。

```math
\mathrm{PR} = \frac{1}{\sum_g w_g \, |\psi(\mathbf{r}_g)|^4}
```

| 項目 | 設定 |
|------|------|
| 動径方向 | Treutler–Ahlrichs M4。H・He 50 点、Li–Ne 75 点、Na–Ar 80 点、K–Kr 90 点 |
| 角度方向 | Lebedev。H–Ne 302 点、Na–Kr 434 点（間引きなし） |
| 原子間の分割 | Becke 分割（Bragg 半径による Treutler の補正） |

この設定は PySCF の数値積分グリッド `level=3`、`prune=None` と同じです。

# 必要環境
* Python 3.11 以降
* NumPy 2.0.2 以降
* Pandas 2.3.3 以降
* SciPy 1.15.0 以降

## 量子化学計算ツール
以下が必要です。
* Gaussian 16（`g16`, `formchk` が `$PATH` から実行できること。`cubegen` は `--cube` を使う場合のみ必要）

# 注意事項
* Gaussian の実行ファイル（`g16`, `formchk`。`--cube` を使う場合は `cubegen` も）を `$PATH` に通しておく必要があります。`ocal` はこれらをサブプロセスとして呼び出します。
* 分子は常に中性閉殻一重項として扱われます。電荷とスピン多重度は `0 1` に固定され、入力ファイルに含まれる電荷・スピン情報は無視されます。
* 汎関数と基底関数系は、過去に報告された OTF・PR の値と同じ条件で比較できるようにするため B3LYP/6-31G(d,p) に固定されています。コマンドラインオプションでは変更できません。
* PR/V も同じ条件で比較できるようにするため、分子体積 V は常に 0.2 Å 固定の格子間隔で積分されます。これもコマンドラインオプションでは変更できません。
* 対応している元素は H–Ca と Ga–Kr です。Sc–Zn は、6-31G(d,p) にf関数が含まれ、f関数を持つ分子に対する検証が不足しているため、現状対応させていません。OTF と PR の計算では、s・p・直交座標型（6 成分）d 関数だけに対応しています。それ以外の基底関数や元素を含む `.fchk` はエラーになります。
* PR と PR/V の値は、cube の格子で PR を積分していた 0.3.0 以前とは異なります。差の大きさは軌道と版によって異なります。S や Se を含む分子では、0.3.0 で約3%の例があり、`cubegen -2` を使っていた 0.2.1 では20%を超えることもあります。V は 0.3.0 から変わりません。
* OTF の値も、cube の格子で OTF を積分していた 0.3.0 以前とはわずかに異なります。差は通常1%未満ですが、`cubegen -2` で計算した値では約2%の例があります。
* 構造ファイルを入力とした場合、OTF と PR の計算前に必ず `Opt=Tight` で構造最適化が実行されます。

# インストール
`ocal` は PyPI では `yu-ocal` という名前で配布されています（import 名・コマンド名はいずれも `ocal` です）。

```bash
pip install yu-ocal
```

NumPy、Pandas、SciPy は自動的にインストールされます。Gaussian 16 は含まれないため、別途インストールが必要です。

## インストールの確認

インストール後、以下を実行して確認できます。

```bash
ocal --help
```

# ocal 使用マニュアル

## 基本的な使い方

```bash
ocal <filename> [options]
```

### 必須引数

- `filename`: 入力ファイルのパス。

`ocal` は 2 種類の入力を受け付け、入力に応じて途中の処理から開始します。

| 入力 | 拡張子 | 実行される処理 |
|------|--------|----------------|
| 構造ファイル | `.gjf`, `.com`, `.xyz`, `.mol`, `.mol2`, `.cif` | gjf 生成 → Gaussian（Opt=Tight）→ formchk → OTF, PR |
| フォーマット済みチェックポイント | `.fchk` | OTF, PR |

`.fchk` を入力とする場合は `-s, --skip-gaussian` が**必須**です。逆に、構造ファイルを入力とする場合は指定できません。

> **注意:** OTF を常に同じ方法で計算するため、`.cube` ファイルは入力できなくなりました。代わりに `.fchk` を入力してください。

> **注意:** `.cif` を入力とした場合、使用されるのは**最初の独立分子**のみです。単位格子内に複数の独立分子が存在する場合（`Z' > 1`）は、注意メッセージが表示されます。

### 基本的な例

```bash
# 分子構造ファイルから一括で計算
ocal xxx.xyz

# 既存の Gaussian フォーマット済みチェックポイントファイルから開始
ocal xxx.fchk -s
```

## オプション

### 計算設定

#### `-c, --cpu <number>`
Gaussian および `cubegen` が使用する CPU 数を指定します。
- **デフォルト**: `4`
- **例**: `ocal xxx.xyz -c 8`

#### `-m, --mem <memory>`
Gaussian が使用するメモリ量を GB 単位で指定します。
- **デフォルト**: `10`
- **例**: `ocal xxx.xyz -m 16`

### 計算の制御

#### `-s, --skip-gaussian`
Gaussian 計算をスキップし、既存の結果を再利用します。入力が `.fchk` の場合は必須で、それ以外の入力では指定できません。
- **デフォルト**: 無効
- **例**: `ocal xxx.fchk -s`

### 可視化

#### `--cube`
計算のあとに、`cubegen` で 4 本の軌道の cube ファイルを生成します。同名のファイルがある場合は上書きされます。
- **デフォルト**: 無効
- **例**: `ocal xxx.fchk -s --cube`

### デバッグ

#### `--debug`
結果の表に、軌道の確認用として `norm_atomic` の列を追加します。
- **デフォルト**: 無効
- **例**: `ocal xxx.fchk -s --debug`

## 実用的な使用例

### 基本的な計算
```bash
# デフォルト実行（Gaussian 16、B3LYP/6-31G(d,p)、Opt=Tight）
ocal xxx.xyz

# 8 CPU・16 GB メモリを使用
ocal xxx.mol -c 8 -m 16

# 結晶構造から最初の独立分子を取り出して計算
ocal xxx.cif
```

### 結果の再利用
```bash
# 既存の fchk から OTF と PR を計算し直す
ocal xxx.fchk -s

# 可視化用の cube ファイルも生成する
ocal xxx.fchk -s --cube
```

## 出力

### 標準出力
`ocal` は入力ファイル名、タイムスタンプ、実行した外部コマンドを表示したのち、結果を表形式で出力します。

```
--------------------------------------------------------------------
 orbital               OTF       PR(Å³)           PR/V        V(Å³)
--------------------------------------------------------------------
 NLUMO        0.0276571134    47.367101   0.1736330669   272.800000
 LUMO         0.0271865073    46.614143   0.1708729568   272.800000
 HOMO         0.0239441419    42.188394   0.1546495367   272.800000
 NHOMO        0.0258915956    49.304041   0.1807332882   272.800000
--------------------------------------------------------------------
```

- **`OTF`**: orbital tail fraction。すべての原子のファンデルワールス半径より外側の領域で、軌道の二乗を積分した値です。
- **`PR(Å³)`**: participation ratio。すなわち軌道が実効的に占める体積です。
- **`PR/V`**: participation ratio を分子体積で割った無次元量です。
- **`V(Å³)`**: 全原子のファンデルワールス球の和集合体積で、間隔 0.2 Å（固定）の立方格子上で積分されます。4 軌道とも同じ値です。

`--debug` を付けると、確認用の値が 1 列追加されます。

- **`norm_atomic`**: PR の計算に使う原子中心格子で積分した `∫|ψ|²`。fchk から読み込んだ軌道の確認に使い、`1.0` に近い値になるはずです。

`norm_atomic` の 1 からのずれが 0.001 を超えた場合は、`--debug` の有無にかかわらず、表の下に警告が表示されます。

### 生成されるファイル
生成されるファイルはすべて入力ファイルと同じディレクトリに、同じベース名で出力されます。

```
<入力ディレクトリ>/
├── <NAME>.gjf          # 生成された Gaussian インプットファイル（Opt=Tight, B3LYP/6-31G(d,p)）
├── <NAME>.log          # Gaussian 出力（Windows 版では .out）
├── <NAME>.chk          # Gaussian チェックポイントファイル
├── <NAME>.fchk         # フォーマット済みチェックポイントファイル（formchk）
├── <NAME>_NLUMO.cube   # 分子軌道 cube ファイル（cubegen。--cube を付けた場合のみ）
├── <NAME>_LUMO.cube
├── <NAME>_HOMO.cube
└── <NAME>_NHOMO.cube
```

#### 出力ファイルの命名
`.gjf` / `.com` を入力とした場合、入力ファイルを上書きしないようにベース名は `<NAME>_ocal` になります。cube ファイルはベース名に軌道名を付した `<NAME>_NLUMO`, `<NAME>_LUMO`, `<NAME>_HOMO`, `<NAME>_NHOMO` という名前です。

`cubegen` に渡される MO のインデックスは、fchk に記録された alpha 電子数 `na` から決定されます（NLUMO = `na+2`, LUMO = `na+1`, HOMO = `na`, NHOMO = `na-1`）。

## 補足

1. **計算時間**: 実行時間のほとんどは Gaussian の構造最適化であり、原子数が増えるほど急激に長くなります。
2. **メモリ使用量**: 大きな分子には十分なメモリを確保してください（`-m`）。
3. **Gaussian のインストール**: Gaussian 16 が必要です。Gaussian に同梱される `formchk` も実行できる状態になっている必要があります。`--cube` を使う場合は `cubegen` も必要です。
4. **cube の格子**: `--cube` を付けた場合、cube ファイルは `cubegen` の `-3`（medium、6 点/Bohr）格子とヘッダーオプション `h` で生成されます。cube ファイルは可視化用で、OTF と PR の計算には使いません。
5. **分子体積**: V はファンデルワールス球の和集合を格子で近似したものです。PR/V を常に同じ条件で比較できるよう、格子間隔は 0.2 Å に固定されています。

## トラブルシューティング

### `Failed to execute g16 / formchk / cubegen` / `Gaussian did not terminate normally` と表示される場合
実行ファイルが見つからないか、Gaussian の計算が正常に終了しませんでした。

- **実行ファイルが見つからない場合**: Gaussian の環境設定スクリプトを読み込むなどして、`g16`, `formchk`（`--cube` を使う場合は `cubegen` も）が `$PATH` に含まれる状態にしてください。
- **Gaussian の計算が正常に終了しなかった場合**: `g16` の場合は SCF の不収束や構造最適化の失敗などが考えられます。作業ディレクトリの `.log`（Windows 版では `.out`）を確認し、問題を解決してから再実行してください。`.gjf` / `.com` を入力した場合、ログ名は `xxx_ocal.log` です。

### `unsupported shell types` / `no integration grid for atomic number` と表示される場合
OTF と PR の計算では対応していない基底関数または元素が fchk ファイルに含まれています。基底関数は直交座標型の d 関数を使う B3LYP/6-31G(d,p)（Gaussian の既定）、元素は H–Ca および Ga–Kr を使ってください。Sc–Zn は、6-31G(d,p) にf関数が含まれるため対応していません。

### `Warning: OTF and PR may be inaccurate` と表示される場合
表示された軌道の全確率 `∫|ψ|²` が 1 から外れています。計算は止まらず、値もそのまま表示されます。

分子どうしを同じ条件で比較できるように、積分の設定は固定しています。

fchk ファイルが壊れているか、対応していない内容を含む可能性があります。`formchk` で作り直してから、もう一度 `ocal` を実行してください。

### 構造ファイルが読み込めない場合
構造ファイルには様々な形式があり、ocal で読み込めないものもあります。以下をお試しください。

1. **別のソフトウェアで形式を変換する**: [Mercury](https://www.ccdc.cam.ac.uk/solutions/software/mercury/) や Open Babel などのソフトウェアでファイルを開き、再エクスポートすると解決する場合があります。
2. **お問い合わせ**: 読み込めないファイルを下記のメールアドレスまでお送りください。対応を検討します。

> **注意:** `.gjf` / `.com` 入力では、`元素記号 x y z` の直交座標形式のみをサポートしています。元素記号の代わりに原子番号を用いた記法、freeze フラグ、Z-matrix、ONIOM 層は受け付けません。

# 著者
[松井研究室, 有機エレクトロニクス研究センター（ROEL）, 山形大学](https://matsui-lab.yz.yamagata-u.ac.jp/)  
岡田 智悠, 尾沢 昂輝, 松井 弘之  
Email: h-matsui[at]yz.yamagata-u.ac.jp  
[at] を @ に置き換えてください
