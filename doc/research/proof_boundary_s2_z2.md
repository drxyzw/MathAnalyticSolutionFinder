# S2・Z2 の WZ 証明における境界の極限（厳密な証明）

[prove_s2.cpp](../../prove_s2.cpp) で構成した WZ 対について、和を取るときに使う2つの極限を厳密に示す。
有限の計算はすべて [prove_s2_boundary.py](../../prove_s2_boundary.py) が有理数で厳密に検査する（出力は results/proof_s2_boundary_check.txt、0 FAIL）。

## 設定

$$F_0(n,k)=(-4)^n\Bigl(2k+3n+\tfrac32\Bigr)\frac{\Gamma(n+1)^2\,\Gamma(2n+1)\,\Gamma(2k+n+1)\,\Gamma(k+2n+1)^2}{\Gamma(n+\tfrac12)^2\,\Gamma(k+n+\tfrac32)^2\,\Gamma(2k+5n+3)} .$$

**WZ 対（いずれも $\Phi(n+1,k)-\Phi(n,k)=\Gamma(n,k+1)-\Gamma(n,k)$ が有理関数の恒等式として厳密に成立。prove_s2.cpp で検査済み）**

| 次数 | Φ | Γ | 重み $w$ |
|---|---|---|---|
| 0次（ζ(3) の式） | $F_0$ | $R_0F_0$ | 1 |
| 1次（S2） | $F_0\Lambda$ | $F_0(R_1+R_0\Lambda)$ | $\lvert\Lambda\rvert$ |
| 2次（Z2） | $F_0Y$ | $F_0(S+R_0Y)$ | $\lvert Y\rvert$ |

**記号**
- $\Lambda=\log4+\psi(k+2n+1)+\psi(k+n+\frac32)-2\psi(n+1)$
- $Y=B(n,k)-B(0,0)-X(n)$
  - $B=\psi'(k+2n+1)-\psi'(k+n+\frac32)+4\psi'(n+1)-2\psi'(n+\frac12)$
  - $X(n)=\sum_{j<n}8/(2j+1)^2$
- 証明書は $R_0=P_0/D$、$R_1=P_1/D$、$S=P_S/D$。分母は $D=(4k+6n+3)(2k+5n+3)(2k+5n+4)(2k+5n+5)(2n+1)^2$。

WZ 恒等式を $0\le n<N$、$0\le k<K$ で足すと、次の有限の恒等式が得られる。

$$\sum_{k<K}\bigl[\Phi(N,k)-\Phi(0,k)\bigr]=\sum_{n<N}\bigl[\Gamma(n,K)-\Gamma(n,0)\bigr].$$

示すべきことは次の2つである。
- (A) $n$ を固定したとき $\Gamma(n,K)\to0$（$K\to\infty$）。
- (B) $\sum_k\Phi(N,k)$ が絶対収束し、$N\to\infty$ で $0$ に近づく。

この2つが示せれば、まず $K\to\infty$、次に $N\to\infty$ として $\sum_k\Phi(0,k)=\sum_n\Gamma(n,0)$ が成り立つ。

## 補題

**補題1（$n$ 方向の一様な幾何的減衰）**

主張：すべての実数 $n,k\ge0$ で $\lvert F_0(n+1,k)/F_0(n,k)\rvert\le 1/8$ が成り立つ。したがって $\lvert F_0(N,k)\rvert\le 8^{-N}F_0(0,k)$ である。

証明：
- 比は $-4\,\mathrm{RN}(n,k)/\mathrm{DEN}(n,k)$ の形の有理関数で、どちらも $n,k\ge0$ で正の1次式の積である。
- 多項式 $\mathrm{DEN}-32\,\mathrm{RN}$ を展開すると、係数はすべて非負になる（63項、全次数10、スクリプトの第1節）。

**補題2（$k$ 方向の減衰）**

主張：$(k+1)^2F_0(0,k)$ は単調非増加である。したがって $0<F_0(0,k)\le F_0(0,0)/(k+1)^2=3/(\pi^2(k+1)^2)$ である。

証明：
- $(k+1)^2\,\mathrm{RK_{den}}(0,k)-(k+2)^2\,\mathrm{RK_{num}}(0,k)$ を展開すると、係数は $25/2,\,209/4,\,171/2,\,273/4,\,53/2,\,4$ で、すべて正である（第2節）。
- $F_0(0,0)=3/\pi^2$ である。

**補題3（重みの評価）**

(i) $\Lambda$ の評価
- $x>0$ で $\log x-1/x<\psi(x)<\log x-1/(2x)$ が成り立つ。
- 上からの評価：$\Lambda<\log4+2\log(k+2n+\tfrac32)-2\log(n+1)+2/(n+1)\le 2+\log4+2\log(k+2)+2\log(n+1)$。ここで $k+2n+\frac32\le(k+2)(n+1)$ を使った。
- 下からの評価：$\Lambda>\log4-1-\tfrac23>-1$。
- 以上から $\lvert\Lambda\rvert\le W(n,k):=4+\log4+2\log(k+2)+2\log(n+1)$ である。

(ii) $Y$ の評価
- $\psi'$ は $(0,\infty)$ で正かつ単調減少である。したがって $\lvert B\rvert\le\psi'(1)+\psi'(\frac32)+4\psi'(1)+2\psi'(\frac12)=\frac{5\pi^2}{6}+\frac{\pi^2}{2}-4+\pi^2<20$。
- $0\le X(n)<\sum_{j\ge0}8/(2j+1)^2=\pi^2$。
- 以上から $\lvert Y(n,k)\rvert<50$ が一様に成り立つ。
- ここでの $Y$ が prove_s2.cpp の定義（$Y(0,k)$ と差分 $\partial_kY=\Delta_kB$、$\partial_nY=\Delta_nB-8/(2n+1)^2$）と一致することは、差分が1つの関数 $B$ の差分であることから従う（第3節で経路独立性も確認）。

**補題4（証明書の増大度）**
- $\deg_kP_0=\deg_kP_1=5$、$\deg_kP_S=3$ で、$\deg_kD=4$ である。また $n,k\ge0$ で $D\ge180>0$ である。
- したがって、各 $n$ を固定すると $\lvert R(n,K)\rvert\le c_n(K+1)$ となる（$R=R_0,R_1,S$）。
- 理由：$R(n,K)/(K+1)$ は $K\ge0$ で連続な有理関数で、次数の差が $\le0$ なので有界である。

## 境界の極限

**(B) $N\to\infty$**

補題1・2・3から、次が成り立つ。
$$\lvert\Phi(N,k)\rvert\le 8^{-N}\frac{3}{\pi^2(k+1)^2}\bigl(W(N,k)+50\bigr).$$

したがって $\sum_k\Phi(N,k)$ は絶対収束し、次の評価が得られる。
$$\Bigl\lvert\sum_k\Phi(N,k)\Bigr\rvert\le 8^{-N}\frac{3}{\pi^2}\Bigl[(54+\log4+2\log(N+1))\,\zeta(2)+2\sum_{k\ge0}\frac{\log(k+2)}{(k+1)^2}\Bigr]=O(8^{-N}\log N)\to0 .$$

**(A) $K\to\infty$（$n$ を固定）**

$\lvert\Gamma(n,K)\rvert\le\lvert F_0(n,K)\rvert\,(\lvert R_\ast\rvert+\lvert R_0\rvert\,w)$ と補題1・2・3・4から、次が成り立つ。
$$\lvert\Gamma(n,K)\rvert\le c_n'\,(K+1)\cdot\frac{3\cdot 8^{-n}}{\pi^2(K+1)^2}\bigl(W(n,K)+50\bigr)=O\!\left(\frac{\log K}{K}\right)\to0 .$$

$\sum_{n<N}$ は有限和なので、そのまま極限を取れる。また、右辺の級数 $\sum_n\Gamma(n,0)$ は補題1により絶対収束する。

**結論**

3つの WZ 対のどれについても $\sum_k\Phi(0,k)=\sum_n\Gamma(n,0)$ が厳密に成り立つ。これで、S2・Z2 の証明で「概略」としていた部分が埋まった。

## 残る前提

S2・Z2 の証明全体で残る前提は、次の2つだけである。
- 左辺の値の計算で使う Chu–Zhang 2014 の Thm 24・Thm 5。原論文は未入手で、Hou–Sun arXiv:2310.03699 の引用 (3.77)(3.78) による。
- Z2 の基準値 $\sum_n\Gamma_0(n,0)$ に使う Au（arXiv:2312.14051）Example IX の ζ(3) の式。ただしこの式は、上の0次の WZ 対からも同じ議論で直接従う。

## 補足

prove_s2.cpp のコメントと証明書ファイルの見出しでは、$F_0$ の $\Gamma(n+1)$ の指数が 3 と誤記されていた。正しくは 2 で、上の式のとおりである。計算で使っている比（`rn_`, `rk_`）は正しい式の比であり、スクリプトの第0節でガンマ関数から直接確認した。
