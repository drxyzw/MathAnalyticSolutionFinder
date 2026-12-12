# MathAnalyticSolutionFinder

## 研究の目的（2026-12-13 改定）
ζ(3)（および奇数ゼータ値）の閉じた形・関係式を、次の3つの方向で探す。解析的計算ではなく、高精度の小数表示を使って数値的に探索する。手法は PSLQ に限らない。
1. **e, γ を含む形：** 例えば ζ(3) = q·e^r·π^s、超越数のべき、e^e 型など。
2. **log p, Γ(k/N), カタラン定数 G, Li_n(1/2) を含む形。**
   - 注：Li₃(1/2) = (7/8)ζ(3) − (π²/12)log 2 + (log³2)/6 は既知。この型（多重対数の値による表示）では ζ(3) に閉じた形がありうるので、検証用のケースに使える。
3. **合成関数の代数性：** sin(ζ(3)) や log(ζ(3)) などが代数的数かどうか。

**改定の理由：** OpenAI（2026-12、未査読）が「π, ζ(3), ζ(5), … は代数的数の上で代数的に独立」と「多重ゼータ値の周期写像は単射」を主張した。論文は、同じ OpenAI の別稿の「軌道の上界」に依存している。これが正しければ、旧目的（π と代数的数だけによる ζ(3) の閉じた形、奇数ゼータ値と π の間の代数的な関係）は否定的に決着する。上の3方向は、この定理の範囲の外にある（e, γ は周期でない。log p, Γ, G, Li_n(1/2) は MT(Z) の外。合成関数は ζ(3) = log α などを含む）。

**旧目的（2026-12-12 まで）：**
1. ζ(3) の解析的表式。例えば π³ × (代数的数)。
2. 奇数ゼータ値の間の関係式。例えば ζ(3)ζ(7) = (代数的数)·ζ(5)²。

## エージェントの役割
- **メインセッション（リード, Opus/Fable）：** ユーザーと対話して、研究方針と実験を決める。詳細は下記の `doc/research/lead.md` を参照。
- **zeta-coder（Sonnet）：** 実装と短い試し実行を担当する。定義は `.claude/agents/zeta-coder.md`。
- **zeta-strategist（Fable 5.2, effort max）：** 探索のアイデアを出す参謀役だけを担当する（コードは書かず、計算も実行しない）。定義は `.claude/agents/zeta-strategist.md`。オーケストレーション（実験の決定・依頼・本番実行・解釈）は引き続きリード（Opus 5.5）が担う。

## ビルド
```
g++ -O2 -std=c++17 main.cpp test.cpp check_recurring_decimal.cpp pslq.cpp bessel.cpp -o main -lmpfr -lgmp -pthread
```
- ビルド設定は `.vscode/tasks.json` と同じ（ただし tasks.json は `-g`）。
- 新しいソースファイルを追加したら、このコマンドと tasks.json の両方を更新すること。
- ライブラリは MPFR と GMP。mpreal ラッパーは `#include <mpreal.h>`、または gmp_util.h を使う。

## データ
- `data/zeta/zeta3.txt` 〜 `zeta99.txt`：奇数ゼータ値、10000桁。元データは `data/zeta/original/zeta3to99.txt`。
- `mpfr::zeta(mpreal(s))`、`mpfr::const_pi()`、`mpfr::const_euler()`、`mpfr::li2` などで、任意の精度の値を直接計算することもできる。

## 既存の道具（作り直さずに再利用する）
- [pslq.h](pslq.h)：
  - `pslq(x, maxNormBound, maxIter)`
  - `findIntegerPolynomial(x, degree)`：(1, x, …, x^d) に対して PSLQ を行う。
  - 戻り値の `status` は Found / PrecisionExhausted / NormBoundReached / MaxIterReached のいずれか。
  - `normBound` は「これより小さいノルムの整数関係は存在しない」ことを意味する。
  - 信頼する桁は精度の80%まで。偽の関係はガードで除外される。
  - **高速版：** 2段階 multipair PSLQ（Bailey 2025、`pslqMultipair2L`）。環境変数 `PSLQ_ALGO=m2l` か `setPslqAlgorithm(PslqAlgo::Multipair2L)` で、`pslq()`・`findIntegerPolynomial` などすべての呼び出しが切り替わる。標準版と比べて15〜55倍速く、検証では関係・normBound・判定力とも同等以上。本番では原則こちらを使う。単体テストは `pslq_m2l_check.cpp`（ビルド行はファイル先頭）。
- [test.cpp](test.cpp) のヘルパー関数：
  - `reportPolynomialSearch(name, x, maxDegree)`：次数 1..maxDegree を順に調べる。
  - `reportPolynomialSearchParallel(targets, digits, maxDegree)`：(ターゲット, 次数) の組を並列に調べる。見つかった関係は2倍の精度で検算する。
  - `reportAlgebraicExpPiSearch(name, xAtPrec, digits, degree, maxDen, maxAbs, piGrid)`：$x=\alpha e^r \pi^s$の形をグリッドで探索する。piGrid=false にすると s=0 に固定する。
  - `reportMultiplicativeSearch(name, x, basis)`：(log x, log 基底…) に対して PSLQ を行う。
  - `reportLogRelationSearch(name, basis)`：∏ b_i^(c_i) = 1 の形の関係を探す。
  - `test_pslq_zeta_multiplicative(digits, maxPrime, zetaArgs, includePi, includeEuler)`：ζ値・π・γ・e・素数・単数の間の積の関係を探す。
- [bessel.h](bessel.h)：I₀, K₀ の高精度評価と、ベッセルモーメント ∫I₀^aK₀^b t^c dt の求積（`bessel::computeMoments`、全モーメントを同じ節点でまとめて計算、刻み幅2通りで精度を自己検査）。実験は `test_pslq_bessel_moments(digits)`。
- [check_recurring_decimal.h](check_recurring_decimal.h)：循環小数かどうかを判定する。
- [grid_search.cpp](grid_search.cpp)：グリッド探索（独立したプログラム）。
- [cf_search.cpp](cf_search.cpp)：多項式連分数（Ramanujan Machine 型）の探索。独立プログラム。メビウス変換 (A+Bt)/(C+Dt) と照合し、ヒットは mpreal で検証する。`./cf_search <F1|F2|F3>[multi] <C> <M> <threads> [stride]`（F1: a_n=-n^6, F2: ζ(2), F3: ζ(5)）、`./cf_search F4[multi] <C> <M> <threads> <Aα> <Ab> [stride]`（a_n=-(αn²+βn+γ)³）、`./cf_search G1 <Ca> <Cb> <M> <threads> [stride]`（a_n, b_n とも2次。多項式収束は Richardson 外挿で扱う）。`./cf_search A6[multi] <αMax> <βMax> <cMax> <threads> [stride] [M]`（a_n=-c·n⁶, b_n=(2n+1)(αn²+αn+β)、Apéry 型。既定 M=20、ターゲットは ζ(3) と対照 π³, π²）。`./cf_search A10[multi] <αMax> <βMax> <γMax> <cMax> <threads> [stride] [M]`（a_n=-c·n¹⁰, b_n=(2n+1)(αu²+βu+γ), u=n(n+1)。1≤α≤αMax（α<0 は b→-b で冗長）。既定 M=20、ターゲットは ζ(5) と対照 π⁵,π⁴,π³,π²、自己検査用の planted。A10multi は ζ(5)·π^k, k∈{-5,-3,-1,0}）。`multi` と G1 は、ζ(3)·π^k の初等関数17種×k∈{-3..0}（定義域外は除外）と対照 ζ(3), e, π の複数ターゲットで照合する。ビルド：`g++ -O2 -std=c++17 cf_search.cpp -o cf_search -lmpfr -lgmp -pthread`

## 決まりごと
- 新しい実験は関数として追加する。
  - PSLQ 系の実験は `test_pslq_*` として [test.cpp](test.cpp) に書き、[test.h](test.h) で宣言する。
  - PSLQ 以外の手法は、必要に応じて新しいファイルにしてよい。
- [main.cpp](main.cpp) では、前回の呼び出しをコメントアウトして残し、今回の呼び出しを1行だけ有効にする。
- **必ず、正解が分かっている検証用のケースを同じ形で含める。** 正しく検出できることを確認してから本題を調べる。
- 結果は `results/<内容>_<digits>digits_<条件>.txt` に保存する。

## 解釈のルール
- PSLQ の判定力の目安：精度 D 桁、ベクトル長 n のとき、係数ノルムがおよそ 10^(0.8·D/n) までの関係を判定できる。
- 「見つからなかった」は証明ではない。ノルムの下限など「どこまで除外できたか」と一緒に報告する。
- 関係が見つかった場合は、必ずより高い精度で検算する。
- PSLQ は「ζ の係数が少なくとも1つ非ゼロ」という条件を課さない。ただし、ノルムの下限はすべての関係に対して成り立つ。したがって「関係なし」という結論はこの条件で弱まらない。

## 計算資源
- 10コア（`nproc`）。
- `std::thread::hardware_concurrency()` は16を返すため、スレッドの詰め込みすぎに注意する。
- 長い計算は、出力をファイルにリダイレクトしてバックグラウンドで実行する。

## リード用の指示
以下はメインセッション（リード）だけに向けた指示。サブエージェントは無視してよい。

@doc/research/lead.md
