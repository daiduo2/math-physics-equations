# 第11讲：热传导方程的柯西问题 — Fourier 变换方法

> [!motivation] 为什么要用 Fourier 变换处理热传导方程？
>
> 上一讲（第10讲）我们用**分离变量法**解决了**有限区间** $[0,l]$ 上的热传导问题。分离变量法的核心是：把 PDE 化为 ODE 后利用 Sturm-Liouville 理论展开。然而，分离变量法的适用前提是**定义域在某个方向是有界的**——这恰恰与"柯西问题"（Cauchy problem，又称初值问题）所考虑的**全空间** $\mathbb{R}$ 或 $\mathbb{R}^n$ 情形不相容。
>
> 本讲的目标是求解**全空间**上的热传导方程：
> $$
> \begin{cases}
> \dfrac{\partial u}{\partial t} = a^2\dfrac{\partial^2 u}{\partial x^2} + f(x,t), & x\in\mathbb{R},\; t>0,\\[6pt]
> u(x,0) = \varphi(x), & x\in\mathbb{R}.
> \end{cases}
> $$
> 这里的困难在于：变量 $x$ 的范围是 $(-\infty,\infty)$，因此傅里叶级数（Fourier series）已经不能直接套用——我们需要的是**傅里叶变换**（Fourier transform），即把傅里叶级数在 $l\to\infty$ 时的极限形式。
>
> 物理上，全空间柯西问题对应于这样的物理场景：考察一根**无限长的均匀细杆**（或一块无限大的平板），其初始温度分布给定，求未来时刻的温度演化。比起有限区间问题，这种设定在物理上更接近"孤立系统"，便于聚焦研究**热扩散机制本身**，排除边界反射带来的复杂性。
>
> 本讲的核心逻辑链是：
>
> 1. **工具准备**：从有限区间的 Fourier 级数出发，取 $l\to\infty$ 的极限，得到**Fourier 变换及其基本性质**；
> 2. **形式求解**：对方程关于 $x$ 取 Fourier 变换，将 PDE 化为关于 $t$ 的 ODE，求解后再逆变换回去；
> 3. **存在性验证**：形式解必须经过严格的合法性检验，才能确认它**确实**是问题的解（包括积分收敛、积分号下求导合法、初值条件满足等）。
>
> 这个"Fourier 变换 → ODE → 逆变换"的三步流程，是处理线性常系数 PDE 全空间问题的通用范式，**不仅是热传导方程**——波动方程、KdV 方程、Schrödinger 方程等都可以沿用这一思路。我们将以热传导方程为范例，把这套方法彻底讲透。

---

## 1. Fourier 变换及其基本性质

### 1.1 从 Fourier 级数到 Fourier 变换的动机

在第04讲中我们已经看到，**有限区间** $[-l, l]$ 上的函数可以展开为 Fourier 级数：

$$
f(x) = \frac{a_0}{2} + \sum_{n=1}^{\infty}\left(a_n \cos\frac{n\pi}{l}x + b_n \sin\frac{n\pi}{l}x\right).
\tag{3.1}
$$

系数公式为

$$
a_n = \frac{1}{l}\int_{-l}^{l} f(\xi)\cos\frac{n\pi}{l}\xi\,\mathrm{d}\xi,\quad
b_n = \frac{1}{l}\int_{-l}^{l} f(\xi)\sin\frac{n\pi}{l}\xi\,\mathrm{d}\xi.
\tag{3.2}
$$

将 (3.2) 代入 (3.1) 式，得到

$$
f(x) = \frac{1}{2l}\int_{-l}^{l} f(\xi)\,\mathrm{d}\xi + \sum_{n=1}^{\infty}\frac{1}{l}\int_{-l}^{l} f(\xi)\cos\frac{n\pi}{l}(x-\xi)\,\mathrm{d}\xi.
$$

> **注意**：课本 (3.1) 式用 $f(x)$ 表示这个有限区间上的函数，但下面要把 $l\to\infty$，所以 $f$ 应当是在 $(-\infty,\infty)$ 上绝对可积的函数。

### 1.2 取 $l\to\infty$ 的极限：Fourier 积分公式

设 $f(x)$ 在 $(-\infty,\infty)$ 上绝对可积，即 $\displaystyle\int_{-\infty}^{\infty}|f(x)|\,\mathrm{d}x < \infty$。当 $l\to\infty$ 时，可以证明

$$
\frac{1}{2l}\int_{-l}^{l} f(\xi)\,\mathrm{d}\xi \;\longrightarrow\; 0.
$$

> **为什么趋于 0？**：由绝对可积性知
> $$
> \left|\frac{1}{2l}\int_{-l}^{l} f(\xi)\,\mathrm{d}\xi\right|
> \leq \frac{1}{2l}\int_{-l}^{l}|f(\xi)|\,\mathrm{d}\xi
> \leq \frac{1}{2l}\int_{-\infty}^{\infty}|f(\xi)|\,\mathrm{d}\xi \;\longrightarrow\; 0,\quad l\to\infty.
> $$

因此 $l\to\infty$ 后，第一项消失，剩下

$$
f(x) = \lim_{l\to\infty}\sum_{n=1}^{\infty}\frac{1}{l}\int_{-l}^{l} f(\xi)\cos\frac{n\pi}{l}(x-\xi)\,\mathrm{d}\xi.
$$

> **这里有一个被教材省略的细节**：右端是一个**黎曼和**（Riemann sum）的极限形式。引入
> $$
> \lambda_n = \frac{n\pi}{l},\qquad \Delta\lambda = \frac{\pi}{l},
> $$
> 就有
> $$
> \frac{1}{l} = \frac{1}{\pi}\,\Delta\lambda,\qquad
> \sum_{n=1}^{\infty}\frac{\pi}{l} = \sum_{n=1}^{\infty}\Delta\lambda.
> $$
> 因此
> $$
> \sum_{n=1}^{\infty}\frac{1}{l}\int_{-l}^{l} f(\xi)\cos\frac{n\pi}{l}(x-\xi)\,\mathrm{d}\xi
> = \frac{1}{\pi}\sum_{n=1}^{\infty}\Delta\lambda \int_{-l}^{l} f(\xi)\cos\lambda_n(x-\xi)\,\mathrm{d}\xi.
> $$
> 当 $l\to\infty$ 时，$\Delta\lambda\to 0$，上式形式上趋于一个黎曼积分——但要注意积分区间也由 $[-l,l]$ 趋于 $(-\infty,\infty)$，所以这是一个**累次极限**。教材用"形式地"一词表示这里省略了严格的极限论证。

记 $\lambda_1 = \dfrac{\pi}{l},\;\lambda_2 = \dfrac{2\pi}{l},\;\ldots,\;\lambda_n = \dfrac{n\pi}{l},\;\ldots$，并令 $\Delta\lambda = \dfrac{\pi}{l} = \lambda_{n+1} - \lambda_n$。于是形式上得到 **Fourier 积分公式**：

$$
f(x) = \frac{1}{\pi}\int_{0}^{\infty}\,\mathrm{d}\lambda\int_{-\infty}^{\infty} f(\xi)\cos\lambda(x-\xi)\,\mathrm{d}\xi.
\tag{3.3}
$$

> **收敛性说明**：教材指出，若 $f(x)$ 绝对可积，则在 $f(x)$ 本身及其导数为连续的点，$f(x)$ 的 Fourier 积分**收敛于** $f(x)$ 在该点的函数值。这一结论的证明属于 Fourier 分析的经典内容（**黎曼-勒贝格引理 + 迪尼条件**），可参考 Fourier 分析教材，本讲不展开。

### 1.3 复数形式与 Fourier 变换的定义

利用 $\cos\lambda(x-\xi)$ 是 $\lambda$ 的偶函数，可以将 (3.3) 写成

$$
f(x) = \frac{1}{2\pi}\int_{-\infty}^{\infty}\,\mathrm{d}\lambda\int_{-\infty}^{\infty} f(\xi)\,e^{i\lambda(x-\xi)}\,\mathrm{d}\xi.
\tag{3.4}
$$

> **推导**：因为
> $$
> \int_{0}^{\infty}\cos\lambda(x-\xi)\,\mathrm{d}\lambda = \frac{1}{2}\int_{-\infty}^{\infty}\cos\lambda(x-\xi)\,\mathrm{d}\lambda,
> $$
> 而 $\sin\lambda(x-\xi)$ 是 $\lambda$ 的奇函数，在 $(-\infty,\infty)$ 上积分为 0，所以
> $$
> \int_{0}^{\infty}\cos\lambda(x-\xi)\,\mathrm{d}\lambda
> = \frac{1}{2}\int_{-\infty}^{\infty}\bigl[\cos\lambda(x-\xi) + i\sin\lambda(x-\xi)\bigr]\,\mathrm{d}\lambda
> = \frac{1}{2}\int_{-\infty}^{\infty} e^{i\lambda(x-\xi)}\,\mathrm{d}\lambda.
> $$
> 代入 (3.3) 式即得 (3.4)。

交换积分顺序（这一步在 $f$ 绝对可积时是合法的），定义

$$
g(\lambda) = \int_{-\infty}^{\infty} f(\xi)\,e^{-i\lambda\xi}\,\mathrm{d}\xi,
\tag{3.5}
$$

则 (3.4) 式变为

$$
f(x) = \frac{1}{2\pi}\int_{-\infty}^{\infty} g(\lambda)\,e^{i\lambda x}\,\mathrm{d}\lambda.
\tag{3.6}
$$

> **定义（Fourier 变换对）**：式 (3.5) 定义的 $g(\lambda) = \mathcal{F}[f](\lambda)$ 称为 $f(x)$ 的 **Fourier 变换**，记作 $F[f]$；式 (3.6) 称为 **Fourier 逆变换**，记作 $F^{-1}[g]$。
>
> **记号约定**：本章沿用课本的记号 $F[f]$ 表示 $f$ 的 Fourier 变换，$F^{-1}[g]$ 表示逆变换。在有些教材中会加帽子记号 $\widehat{f}$ 或波浪号 $\widetilde{f}$，含义相同。

### 1.4 Fourier 变换的基本性质

下面列出课本中提到的五条基本性质。这些性质是后续求解柯西问题的"代数工具箱"，需要逐一熟悉。

#### 性质 1（线性性）

$$
\mathcal{F}[\alpha f_1 + \beta f_2] = \alpha\mathcal{F}[f_1] + \beta\mathcal{F}[f_2].
\tag{3.7}
$$

> **证明**：直接由积分线性性立得。

#### 性质 2（卷积化为乘积）

设 $f_1(x), f_2(x)$ 在 $(-\infty,\infty)$ 上绝对可积，且对给定 $x$，有

$$
f(x) = \int_{-\infty}^{\infty} f_1(x-t)f_2(t)\,\mathrm{d}t.
\tag{3.8}
$$

称 $f$ 是 $f_1$ 和 $f_2$ 的**卷积**，记作 $f = f_1 * f_2$。则

$$
\mathcal{F}[f_1 * f_2] = \mathcal{F}[f_1]\cdot \mathcal{F}[f_2].
\tag{3.9}
$$

> **证明**：
> $$
> \begin{aligned}
> \mathcal{F}[f_1 * f_2](\lambda)
> &= \int_{-\infty}^{\infty} e^{-i\lambda x}\left[\int_{-\infty}^{\infty} f_1(x-t)f_2(t)\,\mathrm{d}t\right]\mathrm{d}x \\
> &= \int_{-\infty}^{\infty} f_2(t)\left[\int_{-\infty}^{\infty} f_1(x-t)\,e^{-i\lambda x}\,\mathrm{d}x\right]\mathrm{d}t.
> \end{aligned}
> $$
> 在内层积分中作变量替换 $u = x-t$，$\mathrm{d}u = \mathrm{d}x$：
> $$
> \int_{-\infty}^{\infty} f_1(x-t)\,e^{-i\lambda x}\,\mathrm{d}x
> = \int_{-\infty}^{\infty} f_1(u)\,e^{-i\lambda(u+t)}\,\mathrm{d}u
> = e^{-i\lambda t}\int_{-\infty}^{\infty} f_1(u)\,e^{-i\lambda u}\,\mathrm{d}u
> = e^{-i\lambda t}\,\mathcal{F}[f_1](\lambda).
> $$
> 因此
> $$
> \begin{aligned}
> \mathcal{F}[f_1 * f_2](\lambda)
> &= \mathcal{F}[f_1](\lambda)\int_{-\infty}^{\infty} f_2(t)\,e^{-i\lambda t}\,\mathrm{d}t \\
> &= \mathcal{F}[f_1](\lambda)\cdot\mathcal{F}[f_2](\lambda). \quad\blacksquare
> \end{aligned}
> $$

> **交换积分顺序的合法性**：上面用到了 Fubini 定理。因为 $f_1, f_2$ 都绝对可积，所以 $f_1(x-t)f_2(t)$ 作为 $(x,t)$ 的函数在 $\mathbb{R}^2$ 上绝对可积，从而可交换积分顺序。

#### 性质 3（乘积化为卷积）

$$
\mathcal{F}[f_1 \cdot f_2] = \frac{1}{2\pi}\,\mathcal{F}[f_1] * \mathcal{F}[f_2].
\tag{3.10}
$$

> **证明**：利用性质 2 证明中类似的 Fubini 定理：
> $$
> \begin{aligned}
> \mathcal{F}[f_1 \cdot f_2](\lambda)
> &= \int_{-\infty}^{\infty} f_1(x)f_2(x)\,e^{-i\lambda x}\,\mathrm{d}x \\
> &= \int_{-\infty}^{\infty} f_1(x)\left[\frac{1}{2\pi}\int_{-\infty}^{\infty} \mathcal{F}[f_2](\mu)\,e^{i\mu x}\,\mathrm{d}\mu\right]e^{-i\lambda x}\,\mathrm{d}x \\
> &= \frac{1}{2\pi}\int_{-\infty}^{\infty} \mathcal{F}[f_2](\mu)\left[\int_{-\infty}^{\infty} f_1(x)\,e^{-i(\lambda-\mu) x}\,\mathrm{d}x\right]\mathrm{d}\mu \\
> &= \frac{1}{2\pi}\int_{-\infty}^{\infty} \mathcal{F}[f_2](\mu)\,\mathcal{F}[f_1](\lambda-\mu)\,\mathrm{d}\mu \\
> &= \frac{1}{2\pi}\,(\mathcal{F}[f_1] * \mathcal{F}[f_2])(\lambda). \quad\blacksquare
> \end{aligned}
> $$

#### 性质 4（导数的 Fourier 变换）

如果 $f(x), f'(x)$ 都可进行 Fourier 变换，且 $|f(x)|\to 0$（当 $|x|\to\infty$），则

$$
\mathcal{F}[f'(x)] = i\lambda\,\mathcal{F}[f(x)].
\tag{3.11}
$$

> **证明**：用分部积分
> $$
> \begin{aligned}
> \mathcal{F}[f'(x)](\lambda)
> &= \int_{-\infty}^{\infty} f'(x)\,e^{-i\lambda x}\,\mathrm{d}x \\
> &= \bigl[f(x)\,e^{-i\lambda x}\bigr]_{x=-\infty}^{\infty} - \int_{-\infty}^{\infty} f(x)\cdot(-i\lambda)\,e^{-i\lambda x}\,\mathrm{d}x.
> \end{aligned}
> $$
> 由 $|x|\to\infty$ 时 $f(x)\to 0$，边界项为 0，得到
> $$
> \mathcal{F}[f'(x)](\lambda) = i\lambda\int_{-\infty}^{\infty} f(x)\,e^{-i\lambda x}\,\mathrm{d}x = i\lambda\,\mathcal{F}[f](\lambda). \quad\blacksquare
> $$

> **推论**：用归纳法可以证明
> $$
> \mathcal{F}[f^{(n)}(x)] = (i\lambda)^n\,\mathcal{F}[f(x)].
> $$
> 这条性质是 Fourier 变换处理 PDE 的核心：每求一次空间导数，等价于在 Fourier 域乘以 $i\lambda$。因此 $n$ 阶常系数线性 ODE/PDE 在 Fourier 域上会化为代数方程。

#### 性质 5（乘以 $x$ 的 Fourier 变换）

如果 $f(x), xf(x)$ 都可进行 Fourier 变换，则

$$
\mathcal{F}[-ixf(x)] = \frac{\mathrm{d}}{\mathrm{d}\lambda}\mathcal{F}[f].
\tag{3.12}
$$

> **证明**：
> $$
> \begin{aligned}
> \frac{\mathrm{d}}{\mathrm{d}\lambda}\mathcal{F}[f](\lambda)
> &= \frac{\mathrm{d}}{\mathrm{d}\lambda}\int_{-\infty}^{\infty} f(x)\,e^{-i\lambda x}\,\mathrm{d}x \\
> &= \int_{-\infty}^{\infty} f(x)\,\frac{\partial}{\partial\lambda}\bigl(e^{-i\lambda x}\bigr)\,\mathrm{d}x \\
> &= \int_{-\infty}^{\infty} f(x)\cdot(-ix)\,e^{-i\lambda x}\,\mathrm{d}x \\
> &= \mathcal{F}[-ixf(x)](\lambda). \quad\blacksquare
> \end{aligned}
> $$

> **微分积分号下求导的合法性**：要求 $f(x)\cdot x\cdot e^{-i\lambda x}$ 关于 $(x,\lambda)$ 的某个导函数可积（即在 $\mathbb{R}^2$ 上绝对可积或满足被积函数控制收敛），这由 $xf(x)$ 的 Fourier 变换存在性保证。

### 1.5 多元 Fourier 变换

完全类似地，可以定义 $n$ 元函数 $f(x_1, \ldots, x_n)$ 的 Fourier 变换：

$$
\mathcal{F}[f] = g(\lambda_1, \ldots, \lambda_n) = \int_{-\infty}^{\infty}\!\cdots\!\int_{-\infty}^{\infty} f(x_1,\ldots,x_n)\,e^{i(\lambda_1 x_1 + \cdots + \lambda_n x_n)}\,\mathrm{d}x_1\!\cdots\!\mathrm{d}x_n.
\tag{3.13}
$$

逆变换为

$$
f(x_1,\ldots,x_n) = \frac{1}{(2\pi)^n}\int_{-\infty}^{\infty}\!\cdots\!\int_{-\infty}^{\infty} g(\lambda_1,\ldots,\lambda_n)\,e^{i(\lambda_1 x_1 + \cdots + \lambda_n x_n)}\,\mathrm{d}\lambda_1\!\cdots\!\mathrm{d}\lambda_n.
\tag{3.14}
$$

多元情形也有类似的性质 1–5，本讲不再逐一列出。

> **关键性质回顾**：从应用的角度看，最重要的两条是
> - **性质 4**：求导 $\leftrightarrow$ 乘 $i\lambda$；
> - **性质 2**：卷积 $\leftrightarrow$ 乘积。
>
> 这两条性质合起来，让 PDE 的卷积积分结构在 Fourier 域变得代数化——这正是 Fourier 变换方法强大之处。

---

## 2. 热传导方程柯西问题的求解

### 2.1 问题的提出

考察一维热传导方程的**柯西问题**（Cauchy problem）：

$$
\begin{cases}
\dfrac{\partial u}{\partial t} = a^2\,\dfrac{\partial^2 u}{\partial x^2} + f(x, t), & x\in\mathbb{R},\; t > 0, \\[8pt]
u(x, 0) = \varphi(x), & x\in\mathbb{R}.
\end{cases}
\tag{3.15-3.16}
$$

> **物理含义**：考察一根无限长的均匀细杆，初始时刻温度分布为 $\varphi(x)$，杆内可以有热源 $f(x,t)$，求未来时刻的温度分布。
>
> **与分离变量法的比较**：分离变量法要求 $x$ 在有界区间上（这样才有 Sturm-Liouville 特征值问题），而 Cauchy 问题对应于 $x\in\mathbb{R}$，分离变量法不再适用，需要新的工具。

先考虑**齐次**情形（$f\equiv 0$）推导出 Poisson 公式 (3.22)，然后用**完全相同的 Fourier 变换法**直接处理非齐次情形（§2.3），无需引入齐次化原理。

### 2.2 齐次方程的形式求解

**形式求解的核心思路**：对方程两边关于 $x$ 取 Fourier 变换，把 PDE 化为关于 $t$ 的常微分方程（ODE），解出后再做 Fourier 逆变换。

记 Fourier 变换 $\mathcal{F}[u(\cdot, t)](\lambda) = \widetilde{u}(\lambda, t)$，$\mathcal{F}[\varphi](\lambda) = \widetilde{\varphi}(\lambda)$。对方程

$$
\frac{\partial u}{\partial t} = a^2\,\frac{\partial^2 u}{\partial x^2}
\tag{3.17}
$$

关于 $x$ 取 Fourier 变换。由性质 4（两次求导），右端化为 $a^2(i\lambda)^2\widetilde{u} = -a^2\lambda^2\widetilde{u}$。左端关于 $x$ 的 Fourier 变换中，可以把对 $t$ 的偏导移到积分号外（因为 $t$ 只是参数）：

$$
\frac{\partial \widetilde{u}}{\partial t}(\lambda, t) = -a^2\lambda^2\,\widetilde{u}(\lambda, t).
\tag{3.19}
$$

> **移到积分号外的合法性**：因为对每个固定的 $t$，$u(x,t)$ 关于 $x$ 绝对可积（这是形式假设），所以
> $$
> \widetilde{u}(\lambda, t) = \int_{-\infty}^{\infty} u(x, t)\,e^{-i\lambda x}\,\mathrm{d}x,
> $$
> 这是一个含参积分。当 $u$ 关于 $(x,t)$ 满足一定光滑性时，可以交换积分与求导：
> $$
> \frac{\partial\widetilde{u}}{\partial t} = \int_{-\infty}^{\infty} \frac{\partial u}{\partial t}\,e^{-i\lambda x}\,\mathrm{d}x = \mathcal{F}\!\left[\frac{\partial u}{\partial t}\right].
> $$

对初始条件 $u(x,0) = \varphi(x)$ 关于 $x$ 取 Fourier 变换，得到

$$
\widetilde{u}(\lambda, 0) = \widetilde{\varphi}(\lambda).
\tag{3.20}
$$

于是 (3.19)–(3.20) 组成一个**带参数 $\lambda$ 的常微分方程的柯西问题**：

$$
\begin{cases}
\dfrac{\mathrm{d}\widetilde{u}}{\mathrm{d}t} = -a^2\lambda^2\,\widetilde{u}, \\[6pt]
\widetilde{u}(\lambda, 0) = \widetilde{\varphi}(\lambda).
\end{cases}
$$

这是一个标准的常系数线性 ODE（关于 $t$），解为

$$
\widetilde{u}(\lambda, t) = \widetilde{\varphi}(\lambda)\,e^{-a^2\lambda^2 t}.
\tag{3.21}
$$

> **直接验证**：$\dfrac{\mathrm{d}}{\mathrm{d}t}\bigl[\widetilde{\varphi}(\lambda)\,e^{-a^2\lambda^2 t}\bigr] = -a^2\lambda^2\,\widetilde{\varphi}(\lambda)\,e^{-a^2\lambda^2 t} = -a^2\lambda^2\,\widetilde{u}(\lambda, t)$，满足方程；$t=0$ 时 $\widetilde{u}(\lambda,0) = \widetilde{\varphi}(\lambda)$，满足初值。

现在对上式两边做 Fourier 逆变换：

$$
u(x, t) = \frac{1}{2\pi}\int_{-\infty}^{\infty} \widetilde{\varphi}(\lambda)\,e^{-a^2\lambda^2 t}\,e^{i\lambda x}\,\mathrm{d}\lambda.
$$

但我们希望把 $\widetilde{\varphi}(\lambda)$ 用它的定义 $\widetilde{\varphi}(\lambda) = \displaystyle\int_{-\infty}^{\infty}\varphi(\xi)\,e^{-i\lambda\xi}\,\mathrm{d}\xi$ 代回去，得到一个**关于 $\varphi(\xi)$ 的单重积分**形式。代入后交换积分顺序：

$$
u(x, t) = \frac{1}{2\pi}\int_{-\infty}^{\infty}\varphi(\xi)\left[\int_{-\infty}^{\infty} e^{-a^2\lambda^2 t}\,e^{i\lambda(x-\xi)}\,\mathrm{d}\lambda\right]\mathrm{d}\xi.
$$

> **交换积分顺序的合法性**：因为 $\varphi$ 绝对可积，且关于 $\lambda$ 的积分收敛（这由下面的 Gauss 积分计算可见），Fubini 定理保证交换合法。

关键是要算出内层积分：

$$
I = \int_{-\infty}^{\infty} e^{-a^2\lambda^2 t + i\lambda(x-\xi)}\,\mathrm{d}\lambda.
$$

这是**复指数加权的 Gauss 积分**。配方：

$$
-a^2\lambda^2 t + i\lambda(x-\xi)
= -a^2 t\left[\lambda^2 - \frac{i(x-\xi)}{a^2 t}\lambda\right]
= -a^2 t\left[\left(\lambda - \frac{i(x-\xi)}{2a^2 t}\right)^2 + \frac{(x-\xi)^2}{4a^4 t^2}\right]
$$

$$
= -a^2 t\left(\lambda - \frac{i(x-\xi)}{2a^2 t}\right)^2 - \frac{(x-\xi)^2}{4a^2 t}.
$$

> **配方细节**：对 $\lambda^2 + b\lambda$ 配方：
> $$
> \lambda^2 + b\lambda = \left(\lambda + \frac{b}{2}\right)^2 - \frac{b^2}{4}.
> $$
> 这里 $b = \dfrac{i(x-\xi)}{a^2 t}$，所以 $-\dfrac{b^2}{4} = -\dfrac{1}{4}\cdot\dfrac{-(x-\xi)^2}{a^4 t^2} = \dfrac{(x-\xi)^2}{4a^4 t^2}$。

作变量替换 $\mu = \lambda - \dfrac{i(x-\xi)}{2a^2 t}$（这是个**平移**，不改变积分路径），则

$$
I = e^{-(x-\xi)^2/(4a^2 t)}\int_{-\infty}^{\infty} e^{-a^2 t \mu^2}\,\mathrm{d}\mu.
$$

> **复平移后积分路径仍为实轴**：因为被积函数 $e^{-a^2 t \mu^2}$ 是**整函数**（在复平面全纯），且沿实轴收敛，沿水平方向的位移不改变积分值（由 Cauchy 定理 + 远处趋于 0）。这一点教材用"利用复变函数的积分计算"一笔带过，但对首次接触的同学需要意识到。

剩下的积分是**标准 Gauss 积分**：

$$
\int_{-\infty}^{\infty} e^{-a^2 t \mu^2}\,\mathrm{d}\mu = \sqrt{\frac{\pi}{a^2 t}} = \frac{\sqrt{\pi}}{a\sqrt{t}}.
$$

> **回忆**：$\displaystyle\int_{-\infty}^{\infty} e^{-\alpha \mu^2}\,\mathrm{d}\mu = \sqrt{\dfrac{\pi}{\alpha}}$（$\alpha > 0$）。这里 $\alpha = a^2 t > 0$（$t > 0$）。

把 $I$ 代回：

$$
I = \frac{\sqrt{\pi}}{a\sqrt{t}}\,\exp\!\left(-\frac{(x-\xi)^2}{4a^2 t}\right) = \frac{1}{a\sqrt{t}}\sqrt{\pi}\,e^{-(x-\xi)^2/(4a^2 t)}.
$$

最终得到

$$
u(x, t) = \frac{1}{2\pi}\int_{-\infty}^{\infty}\varphi(\xi)\cdot\frac{\sqrt{\pi}}{a\sqrt{t}}\,e^{-(x-\xi)^2/(4a^2 t)}\,\mathrm{d}\xi.
$$

化简即得 **Poisson 公式**（齐次情形）：

$$
\boxed{\;u(x, t) = \frac{1}{2a\sqrt{\pi t}}\int_{-\infty}^{\infty}\varphi(\xi)\,\exp\!\left(-\frac{(x-\xi)^2}{4a^2 t}\right)\mathrm{d}\xi.\;}
\tag{3.22}
$$

> **Poisson 公式的物理意义**：
> - 指数函数 $\exp\!\left(-\dfrac{(x-\xi)^2}{4a^2 t}\right)$ 是关于 $(x-\xi)$ 的 Gauss 函数，中心在 $\xi = x$，宽度量级 $\sqrt{t}$。
> - 因子 $\dfrac{1}{2a\sqrt{\pi t}}$ 是归一化系数，使得当 $t\to 0^+$ 时它趋于 $\delta(x-\xi)$ 形式的"脉冲"。
> - 物理上，这意味着初始温度 $\varphi(\xi)$ 在位置 $\xi$ 处的"热脉冲"会随时间扩散——每个初始点上的温度都会按 Gauss 核向四周扩散，整个解就是这些 Gauss 脉冲的**加权叠加**。
> - **与波动方程对比**：波动方程的 d'Alembert 公式是 $u(x,t) = \dfrac{1}{2}[\varphi(x+at) + \varphi(x-at)] + \dfrac{1}{2a}\int_{x-at}^{x+at}\psi(\xi)\,\mathrm{d}\xi$，信号**只在有限区间** $[x-at, x+at]$ 内有贡献；而热方程 (3.22) 式中积分范围是 $(-\infty,\infty)$，**整个空间都对 $u(x,t)$ 有贡献**。这就是热传导"无限传播速度"的数学表现。

### 2.3 非齐次方程：直接 Fourier 变换

非齐次情形 (3.15)–(3.16) 的处理思路与齐次情形**完全一致**——继续沿用"对方程关于 $x$ 取 Fourier 变换 → 解 ODE → 逆变换"的范式。**无需引入齐次化原理**。

#### 2.3.1 对方程两边取 Fourier 变换

记 Fourier 变换（$t$ 视为参数）：

$$
\widetilde{u}(\lambda, t) = \mathcal{F}[u(\cdot, t)](\lambda),\quad
\widetilde{f}(\lambda, t) = \mathcal{F}[f(\cdot, t)](\lambda),\quad
\widetilde{\varphi}(\lambda) = \mathcal{F}[\varphi](\lambda).
$$

对方程 $\dfrac{\partial u}{\partial t} = a^2\,\dfrac{\partial^2 u}{\partial x^2} + f(x, t)$ 关于 $x$ 取 Fourier 变换：

- 左端：$\dfrac{\partial u}{\partial t}$ 关于 $x$ 的 Fourier 变换，把对 $t$ 的偏导移到积分号外（$t$ 为参数），得 $\dfrac{\partial \widetilde{u}}{\partial t}$；
- 右端第一项：由性质 4（两次求导），$a^2\,\dfrac{\partial^2 u}{\partial x^2}$ 的 Fourier 变换为 $-a^2\lambda^2\,\widetilde{u}$；
- 右端第二项：直接得 $\widetilde{f}(\lambda, t)$。

> **把 $\partial/\partial t$ 移到积分号外的合法性**：固定 $t$，$\widetilde{u}(\lambda, t) = \int u(x,t)\,e^{-i\lambda x}\,\mathrm{d}x$。只要 $u$ 关于 $(x,t)$ 满足一定光滑性，且对 $t$ 的偏导在 Fourier 变换意义下合法，就可以交换积分与求导。本讲形式地使用这一假设。

于是得到关于 $t$ 的**一阶线性常微分方程**（ODE）：

$$
\boxed{\;
\frac{\partial \widetilde{u}}{\partial t}(\lambda, t) = -a^2\lambda^2\,\widetilde{u}(\lambda, t) + \widetilde{f}(\lambda, t).\;}
\tag{$\star$}
$$

初始条件 $\widetilde{u}(\lambda, 0) = \widetilde{\varphi}(\lambda)$。

> **ODE 的系数 $-a^2\lambda^2$**：这正是 Fourier 变换把 $\partial^2/\partial x^2$ "翻译"成的乘法因子。由 $\lambda^2 \geq 0$，系数非正，因此解的"高频分量"（$|\lambda|$ 大）会按 $e^{-a^2\lambda^2 t}$ **指数衰减**——这就是热传导过程"平滑"初始数据的频域解释。

#### 2.3.2 用积分因子法解 ODE

ODE ($\star$) 是一个标准的**一阶线性非齐次 ODE**。用**积分因子法**：

两边乘以 $e^{a^2\lambda^2 t}$：

$$
\frac{\partial}{\partial t}\Bigl[e^{a^2\lambda^2 t}\,\widetilde{u}(\lambda, t)\Bigr] = e^{a^2\lambda^2 t}\,\widetilde{f}(\lambda, t).
$$

> **积分因子的来源**：对一阶线性 ODE $y' + p(t)y = q(t)$，积分因子为 $e^{\int p\,\mathrm{d}t}$。这里"关于 $t$"的系数是 $a^2\lambda^2$（常数），所以积分因子是 $e^{a^2\lambda^2 t}$。

对 $t$ 从 $0$ 到 $t$ 积分：

$$
e^{a^2\lambda^2 t}\,\widetilde{u}(\lambda, t) - e^{0}\cdot\widetilde{u}(\lambda, 0) = \int_0^t e^{a^2\lambda^2 \tau}\,\widetilde{f}(\lambda, \tau)\,\mathrm{d}\tau.
$$

代入初值 $\widetilde{u}(\lambda, 0) = \widetilde{\varphi}(\lambda)$，整理得

$$
\widetilde{u}(\lambda, t) = \widetilde{\varphi}(\lambda)\,e^{-a^2\lambda^2 t} + \int_0^t e^{-a^2\lambda^2 (t-\tau)}\,\widetilde{f}(\lambda, \tau)\,\mathrm{d}\tau.
\tag{3.30}
$$

> **两项的物理意义**：
> - **第一项** $\widetilde{\varphi}(\lambda)\,e^{-a^2\lambda^2 t}$：初始温度 $\varphi$ 在 Fourier 域的"自由演化"，按 Gauss 型 $e^{-a^2\lambda^2 t}$ 衰减。
> - **第二项** $\displaystyle\int_0^t e^{-a^2\lambda^2 (t-\tau)}\widetilde{f}(\lambda, \tau)\,\mathrm{d}\tau$：热源 $f$ 的累积贡献。$\tau$ 时刻的热源脉冲经过时间 $(t-\tau)$ 演化到当前时刻，权重为 $e^{-a^2\lambda^2 (t-\tau)}$。

> **与齐次情形 (3.21) 的关系**：令 $f \equiv 0$，$\widetilde{f} \equiv 0$，第二项消失，(3.30) 退化为齐次情形 (3.21)。这是连续依赖性的体现。

#### 2.3.3 Fourier 逆变换回到 $x$ 空间

对 (3.30) 两边取 Fourier 逆变换 $\mathcal{F}^{-1}$：

$$
u(x, t) = \mathcal{F}^{-1}\!\left[\widetilde{\varphi}\,e^{-a^2\lambda^2 t}\right](x) + \mathcal{F}^{-1}\!\left[\int_0^t e^{-a^2\lambda^2 (t-\tau)}\,\widetilde{f}(\lambda, \tau)\,\mathrm{d}\tau\right](x).
$$

**第一项**：由 §2.2 的推导，立即给出 Poisson 公式 (3.22)：

$$
\mathcal{F}^{-1}\!\left[\widetilde{\varphi}\,e^{-a^2\lambda^2 t}\right](x)
= \frac{1}{2a\sqrt{\pi t}}\int_{-\infty}^{\infty}\varphi(\xi)\,e^{-(x-\xi)^2/(4a^2 t)}\,\mathrm{d}\xi.
$$

**第二项**：交换积分与逆变换的顺序（Fubini 定理，因为 $f$ 关于 $x$ 绝对可积，且 $\widetilde{f}$ 关于 $\lambda$ 衰减足够快）：

$$
\mathcal{F}^{-1}\!\left[\int_0^t e^{-a^2\lambda^2 (t-\tau)}\,\widetilde{f}(\lambda, \tau)\,\mathrm{d}\tau\right](x)
= \int_0^t \mathcal{F}^{-1}\!\left[e^{-a^2\lambda^2 (t-\tau)}\,\widetilde{f}(\lambda, \tau)\right](x)\,\mathrm{d}\tau.
$$

> **交换顺序的合法性**：被积函数 $(x, \tau, \lambda) \mapsto e^{-a^2\lambda^2 (t-\tau)}\widetilde{f}(\lambda, \tau)\,e^{i\lambda x}$ 在 $\mathbb{R}^2 \times [0,t]$ 上绝对可积（Gauss 衰减保证这一点），由 Fubini 定理可交换。

固定 $\tau$，考察内层逆变换。把 $\widetilde{f}$ 的定义 $\widetilde{f}(\lambda, \tau) = \displaystyle\int_{-\infty}^{\infty} f(\xi, \tau)\,e^{-i\lambda\xi}\,\mathrm{d}\xi$ 代入：

$$
\mathcal{F}^{-1}\!\left[e^{-a^2\lambda^2 (t-\tau)}\,\widetilde{f}(\lambda, \tau)\right](x)
= \frac{1}{2\pi}\int_{-\infty}^{\infty}\left[\int_{-\infty}^{\infty} f(\xi, \tau)\,e^{-i\lambda\xi}\,\mathrm{d}\xi\right]e^{-a^2\lambda^2 (t-\tau)}\,e^{i\lambda x}\,\mathrm{d}\lambda.
$$

再交换 $\xi$ 与 $\lambda$ 的积分顺序（Fubini 定理），并把 $f(\xi,\tau)$ 提到内层积分外：

$$
= \int_{-\infty}^{\infty} f(\xi, \tau)\left[\frac{1}{2\pi}\int_{-\infty}^{\infty} e^{-a^2\lambda^2 (t-\tau)}\,e^{i\lambda(x-\xi)}\,\mathrm{d}\lambda\right]\mathrm{d}\xi.
$$

方括号里的内层积分与 §2.2 中的 $I$ **形式完全相同**，只是把 $t$ 换成 $(t-\tau)$。直接套用 §2.2 的 Gauss 积分结果：

$$
\frac{1}{2\pi}\int_{-\infty}^{\infty} e^{-a^2\lambda^2 (t-\tau)}\,e^{i\lambda(x-\xi)}\,\mathrm{d}\lambda
= \frac{1}{2a\sqrt{\pi (t-\tau)}}\,e^{-(x-\xi)^2/(4a^2 (t-\tau))}.
$$

> **再次用到 §2.2 的核心计算**：复指数加权的 Gauss 积分 $\displaystyle\int_{-\infty}^{\infty} e^{-a^2 s \lambda^2}\,e^{i\lambda \eta}\,\mathrm{d}\lambda = \dfrac{\sqrt{\pi}}{a\sqrt{s}}\,e^{-\eta^2/(4a^2 s)}$。这里 $s = t-\tau > 0$，$\eta = x-\xi$。

代回，得

$$
\mathcal{F}^{-1}\!\left[e^{-a^2\lambda^2 (t-\tau)}\,\widetilde{f}(\lambda, \tau)\right](x)
= \frac{1}{2a\sqrt{\pi (t-\tau)}}\int_{-\infty}^{\infty} f(\xi, \tau)\,e^{-(x-\xi)^2/(4a^2 (t-\tau))}\,\mathrm{d}\xi.
$$

最后对 $\tau$ 积分：

$$
\int_0^t \frac{1}{2a\sqrt{\pi (t-\tau)}}\int_{-\infty}^{\infty} f(\xi, \tau)\,e^{-(x-\xi)^2/(4a^2 (t-\tau))}\,\mathrm{d}\xi\,\mathrm{d}\tau.
$$

#### 2.3.4 完整的非齐次 Cauchy 问题的解

把第一项与第二项合起来，得到**非齐次 Cauchy 问题 (3.15)–(3.16) 的完整解**：

$$
\boxed{\;
u(x, t) = \underbrace{\frac{1}{2a\sqrt{\pi t}}\int_{-\infty}^{\infty}\varphi(\xi)\,e^{-(x-\xi)^2/(4a^2 t)}\,\mathrm{d}\xi}_{\text{初始温度的自由扩散}}
\;+\;
\underbrace{\int_0^t\frac{\mathrm{d}\tau}{2a\sqrt{\pi (t-\tau)}}\int_{-\infty}^{\infty} f(\xi, \tau)\,e^{-(x-\xi)^2/(4a^2 (t-\tau))}\,\mathrm{d}\xi}_{\text{热源的累积贡献}}.\;}
\tag{3.29}
$$

> **对比波动方程的非齐次解（Duhamel 形式）**：
> 波动方程的非齐次 Cauchy 问题的解可以写成
> $$
> u(x, t) = \frac{1}{2}[\varphi(x+at)+\varphi(x-at)] + \frac{1}{2a}\int_{x-at}^{x+at}\psi(\xi)\,\mathrm{d}\xi
> + \frac{1}{2a}\int_0^t \mathrm{d}\tau\int_{x-a(t-\tau)}^{x+a(t-\tau)} f(\xi, \tau)\,\mathrm{d}\xi,
> $$
> 这里热源项是对**有限依赖域** $[x-a(t-\tau), x+a(t-\tau)]$ 积分。
>
> 而热方程 (3.29) 中热源项是对**全空间** $\mathbb{R}$ 积分——这再次反映了热传导"无限传播速度"的特点。

> **与齐次情形 (3.22) 的关系**：令 $f \equiv 0$，第二项消失，(3.29) 退化为 (3.22)。

> **形式验证（教材要求）**：教材把"非齐次情形 (3.29) 确实是 Cauchy 问题 (3.15)–(3.16) 的解"的严格验证留作习题（课本 p.62 习题 4）。核心思路：
> 1. **第一项** 满足齐次方程和初始条件 $\varphi$（已经在 §3 中验证）；
> 2. **第二项** 关于初值 $u(x,0) = 0$ 是显然的（积分上下限重合）；
> 3. **第二项** 关于方程 $u_t = a^2 u_{xx} + f(x,t)$ 的验证，需要在积分号下求导，并利用 $f(x,\tau)$ 在 $\tau \to t$ 处的极限行为（与 §3 的有界性论证类似）。
>
> 这是一个比较繁琐但概念上不困难的工作，本讲义就不重复展开，留给读者作为练习。

---

## 3. 解的存在性 — 形式解 (3.22) 确实是 Cauchy 问题 (3.17)–(3.18) 的解

到目前为止，我们只是**形式地**推出了 (3.22)。要确认它确实是问题的解，必须验证三件事：

1. **积分 (3.22) 是收敛的**，并且解 $u(x,t)$ 有界；
2. **积分号下求导合法**，即 $u$ 满足方程 (3.17)；
3. **初值条件成立**，即 $u(x,t) \to \varphi(x_0)$（$t\to 0^+$，$x\to x_0$）。

下面逐步验证。

### 3.1 解的有界性

**假设**：$\varphi(x)$ 连续且有界，即 $|\varphi(x)| \leq M$（$M$ 为常数）。

**计算**：对 (3.22) 式取绝对值：

$$
|u(x, t)| \leq \frac{1}{2a\sqrt{\pi t}}\int_{-\infty}^{\infty}|\varphi(\xi)|\,e^{-(x-\xi)^2/(4a^2 t)}\,\mathrm{d}\xi
\leq \frac{M}{2a\sqrt{\pi t}}\int_{-\infty}^{\infty} e^{-(x-\xi)^2/(4a^2 t)}\,\mathrm{d}\xi.
$$

作替换 $\zeta = \dfrac{\xi - x}{2a\sqrt{t}}$（即 $\xi = x + 2a\sqrt{t}\,\zeta$，$\mathrm{d}\xi = 2a\sqrt{t}\,\mathrm{d}\zeta$）：

$$
|u(x, t)| \leq \frac{M}{2a\sqrt{\pi t}}\cdot 2a\sqrt{t}\int_{-\infty}^{\infty} e^{-\zeta^2}\,\mathrm{d}\zeta = \frac{M}{\sqrt{\pi}}\cdot\sqrt{\pi} = M.
$$

因此 $|u(x, t)| \leq M$，**积分 (3.22) 收敛**，且 $u$ 与 $\varphi$ 有同样的界。

> **关键步骤**：$\int_{-\infty}^{\infty} e^{-\zeta^2}\,\mathrm{d}\zeta = \sqrt{\pi}$。这个积分常数**恰好与系数 $1/(2a\sqrt{\pi t})$ 中的 $\sqrt{\pi}$ 抵消**，使得 $u$ 的界与 $M$ 严格相等，这是 Poisson 公式的一个重要性质。

### 3.2 解满足方程 (3.17)

**目标**：证明当 $t > 0$ 时，(3.22) 式给出的 $u(x,t)$ 满足 $u_t = a^2 u_{xx}$。

**(a) 高斯核本身的性质**

记 $G(x, t) = \dfrac{1}{2a\sqrt{\pi t}}\,e^{-x^2/(4a^2 t)}$。直接计算可知

$$
\frac{\partial G}{\partial t} = a^2\frac{\partial^2 G}{\partial x^2}.
\tag{$\star$}
$$

> **验证**：对 $t$ 求导
> $$
> \frac{\partial G}{\partial t} = G\cdot\left(-\frac{1}{2t} + \frac{x^2}{4a^2 t^2}\right).
> $$
> 对 $x$ 求二阶导
> $$
> \frac{\partial G}{\partial x} = G\cdot\left(-\frac{x}{2a^2 t}\right),\quad
> \frac{\partial^2 G}{\partial x^2} = G\cdot\left(-\frac{1}{2a^2 t} + \frac{x^2}{4a^4 t^2}\right).
> $$
> 因此
> $$
> a^2\frac{\partial^2 G}{\partial x^2} = G\cdot\left(-\frac{1}{2t} + \frac{x^2}{4a^2 t^2}\right) = \frac{\partial G}{\partial t}.
> $$

**(b) 积分号下求导的合法性**

(3.22) 式中 $u(x,t)$ 是高斯核与 $\varphi$ 的卷积：

$$
u(x, t) = \int_{-\infty}^{\infty} G(x - \xi, t)\,\varphi(\xi)\,\mathrm{d}\xi.
$$

要证明 $u$ 满足方程，等价于证明对 $t > 0$，可以在积分号下求关于 $t$ 和 $x$ 的偏导。教材 p.60–61 只说"这一点是不难验证的"，下面我们把它彻底补全。

> **积分号下求导的一般条件**：若含参积分
> $$
> I(x,t) = \int_{-\infty}^{\infty} g(x,t,\xi)\,\mathrm{d}\xi
> $$
> 满足：
> 1. $g(x,t,\xi)$ 以及 $\partial_x g$, $\partial_t g$ 都是 $(x,t,\xi)$ 的连续函数；
> 2. 对任意紧集 $K \subset \mathbb{R}\times(0,\infty)$，存在与 $(x,t)\in K$ 无关的可积函数 $h(\xi)\in L^1(\mathbb{R})$，使得
> $$
> |\partial_x g(x,t,\xi)| \leq h(\xi),\quad |\partial_t g(x,t,\xi)| \leq h(\xi),\qquad \forall\,(x,t)\in K,\;\xi\in\mathbb{R},
> $$
>
> 则在 $K$ 上成立
> $$
> \frac{\partial I}{\partial x}(x,t) = \int_{-\infty}^{\infty} \frac{\partial g}{\partial x}(x,t,\xi)\,\mathrm{d}\xi,\qquad
> \frac{\partial I}{\partial t}(x,t) = \int_{-\infty}^{\infty} \frac{\partial g}{\partial t}(x,t,\xi)\,\mathrm{d}\xi.
> $$
> 这个结论就是**积分号下求导定理**（控制收敛 / Weierstrass M-判别法的连续版本）。

下面验证我们的被积函数 $g(x,t,\xi) = G(x-\xi,t)\,\varphi(\xi)$ 满足上述条件。

**(i) 高斯核导数的一般结构**

设 $K = [x_1,x_2]\times[t_1,t_2]$ 是 $\mathbb{R}\times(0,\infty)$ 中任意紧集，其中 $0 < t_1 \leq t_2 < \infty$。记

$$
G(x-\xi,t) = \frac{1}{2a\sqrt{\pi t}}\,\exp\!\left(-\frac{(x-\xi)^2}{4a^2 t}\right).
$$

对 $G$ 关于 $x$ 求 $k$ 阶偏导，其一般形式为

$$
\frac{\partial^k G}{\partial x^k}(x-\xi,t) = G(x-\xi,t)\cdot\frac{1}{(2a^2 t)^{k/2}}\,H_k\!\left(\frac{x-\xi}{2a\sqrt{t}}\right),
\tag{$\star\star$}
$$

其中 $H_k$ 是 $k$ 阶 Hermite 多项式（前几个：$H_0(s)=1$, $H_1(s)=-2s$, $H_2(s)=4s^2-2$）。

> **Hermite 多项式增长性**：$H_k(s)$ 是 $s$ 的 $k$ 次多项式，因此存在常数 $C_k > 0$ 使得
> $$
> |H_k(s)| \leq C_k\,(1+|s|)^k,\qquad \forall s\in\mathbb{R}.
> $$

**(ii) 构造可积控制函数**

当 $|\xi|$ 充分大时（具体地，取 $|\xi| \geq 2\max\{|x_1|,|x_2|\}$），对任意 $x\in[x_1,x_2]$ 都有

$$
|x-\xi| \geq |\xi| - |x| \geq |\xi| - \max\{|x_1|,|x_2|\} \geq \frac{|\xi|}{2}.
$$

于是

$$
|x-\xi|^2 \geq \frac{|\xi|^2}{4}.
$$

因为 $t \leq t_2$，所以

$$
G(x-\xi,t) \leq \frac{1}{2a\sqrt{\pi t_1}}\,\exp\!\left(-\frac{|\xi|^2}{16a^2 t_2}\right).
\tag{$\dagger$}
$$

> **为什么可以取 $t_1$ 和 $t_2$？**：$G(x-\xi,t)$ 关于 $t$ 在 $t > 0$ 时先增后减，但对于固定的 $|x-\xi| > 0$，当 $t\in[t_1,t_2]$ 时它是有界的；更直接地，$\dfrac{1}{\sqrt{t}} \leq \dfrac{1}{\sqrt{t_1}}$ 给出系数的控制，指数部分 $-\dfrac{|x-\xi|^2}{4a^2 t} \leq -\dfrac{|x-\xi|^2}{4a^2 t_2}$ 给出衰减的控制。

再看多项式因子。由 $(\star\star)$ 和 Hermite 多项式的增长性，

$$
\left|\frac{\partial^k G}{\partial x^k}(x-\xi,t)\right|
\leq \frac{C_k}{2a\sqrt{\pi t_1}\,(2a^2 t_1)^{k/2}}\,
\left(1 + \frac{|x-\xi|}{2a\sqrt{t_1}}\right)^k
\exp\!\left(-\frac{|\xi|^2}{16a^2 t_2}\right).
$$

由于 $x\in[x_1,x_2]$ 有界，当 $|\xi|$ 充分大时 $|x-\xi| \leq 2|\xi|$，因此

$$
\left(1 + \frac{|x-\xi|}{2a\sqrt{t_1}}\right)^k \leq C'_k\,(1+|\xi|)^k,
$$

其中 $C'_k$ 是只依赖于 $K$ 和 $k$ 的常数。

综上，对任意整数 $k\geq 0$，存在常数 $A_k = A_k(K) > 0$，使得

$$
\left|\frac{\partial^k G}{\partial x^k}(x-\xi,t)\right| \leq A_k\,(1+|\xi|)^k\,\exp\!\left(-\frac{|\xi|^2}{16a^2 t_2}\right),
\qquad \forall\,(x,t)\in K,\;|\xi|\geq R,
\tag{$\ddagger$}
$$

其中 $R = R(K)$ 是某个充分大的正数。

> **为什么这是可积的？**：函数 $(1+|\xi|)^k\,e^{-c|\xi|^2}$（$c = 1/(16a^2t_2) > 0$）在 $\mathbb{R}$ 上是可积的。这是因为指数衰减 $e^{-c|\xi|^2}$ 比任何多项式增长 $(1+|\xi|)^k$ 都快。

**(iii) 对 $t$ 的偏导数**

类似地，$G_t(x-\xi,t) = a^2 G_{xx}(x-\xi,t)$（这就是 ($\star$) 式）。因此关于 $t$ 的偏导数可以转化为关于 $x$ 的二阶偏导数，再用 $(\ddagger)$ 式（取 $k=2$）得到控制函数。也可以直接计算：

$$
\frac{\partial G}{\partial t}(x-\xi,t) = G(x-\xi,t)\cdot\left(-\frac{1}{2t} + \frac{(x-\xi)^2}{4a^2 t^2}\right),
$$

同样存在可积控制函数

$$
\left|\frac{\partial G}{\partial t}(x-\xi,t)\right| \leq A_0(K)\,\left(1+|\xi|^2\right)\,\exp\!\left(-\frac{|\xi|^2}{16a^2 t_2}\right),
\qquad (x,t)\in K,\;|\xi|\geq R.
$$

**(iv) 由 Weierstrass M-判别法得到一致收敛**

由于 $|\varphi(\xi)| \leq M$，由 $(\ddagger)$ 式知

$$
\left|\frac{\partial^k G}{\partial x^k}(x-\xi,t)\,\varphi(\xi)\right|
\leq M A_k\,(1+|\xi|)^k\,e^{-|\xi|^2/(16a^2 t_2)},
\qquad \forall\,(x,t)\in K.
$$

右端是与 $(x,t)$ 无关的可积函数。因此由 **Weierstrass M-判别法**，含参积分

$$
\int_{-\infty}^{\infty} \frac{\partial^k G}{\partial x^k}(x-\xi,t)\,\varphi(\xi)\,\mathrm{d}\xi
$$

在紧集 $K$ 上关于 $(x,t)$ **一致收敛**（并且是绝对一致收敛）。

**(v) 验证 $u$ 满足方程**

由积分号下求导定理，对 $t > 0$：

$$
\frac{\partial u}{\partial t}(x,t) = \int_{-\infty}^{\infty} \frac{\partial G}{\partial t}(x-\xi,t)\,\varphi(\xi)\,\mathrm{d}\xi,
$$

$$
\frac{\partial^2 u}{\partial x^2}(x,t) = \int_{-\infty}^{\infty} \frac{\partial^2 G}{\partial x^2}(x-\xi,t)\,\varphi(\xi)\,\mathrm{d}\xi.
$$

再由高斯核本身满足热方程 ($\star$) 式：

$$
\frac{\partial G}{\partial t}(x-\xi,t) = a^2\frac{\partial^2 G}{\partial x^2}(x-\xi,t),
$$

代入即得

$$
\frac{\partial u}{\partial t}(x,t) = a^2\frac{\partial^2 u}{\partial x^2}(x,t),
\qquad t > 0.
$$

> **局部性是关键**：上面的证明对任意紧集 $K\subset\mathbb{R}\times(0,\infty)$ 都成立。由于 $(x,t)$ 的任意性（只要 $t > 0$），我们就证明了 $u$ 在整个区域 $\mathbb{R}\times(0,\infty)$ 上满足方程。

**(vi) 课本视角：逐点取有界邻域**

上面我们用"任意紧集 $K$ 上的一致收敛"来论证，这是现代分析中常见的表述。但课本（p.60–61）采用的是另一种等价表述：**对每个点 $(x_0, t_0)$（$t_0>0$），取它的一个有界邻域 $\omega$，证明求导后的积分在 $\omega$ 上一致收敛**。两种方法本质相同，但课本的表述更贴近初学者的直觉，下面把它补全。

**Step 1：固定一点 $P_0 = (x_0, t_0)$，取邻域**

因为 $t_0 > 0$，我们可以取一个以 $P_0$ 为中心的矩形邻域

$$
\omega = [x_0 - r,\; x_0 + r] \times [t_1,\; t_2],
\qquad 0 < t_1 < t_0 < t_2,\quad r > 0.
$$

例如最简单且对称的选择：

$$
t_1 = \frac{t_0}{2},\quad t_2 = \frac{3t_0}{2},\quad r = 1.
$$

这样 $\omega$ 是 $\mathbb{R}\times(0,\infty)$ 中的**有界闭集**（即紧集），且完全包含在 $\{t>0\}$ 中。

**Step 2：在 $\omega$ 内构造一致控制函数**

以 $u_x$ 为例。由 (3.22) 式，形式地对 $x$ 求导一次得

$$
\frac{\partial u}{\partial x}(x,t) = \frac{1}{2a\sqrt{\pi}}\int_{-\infty}^{\infty} \varphi(\xi)\,\frac{-(x-\xi)}{2a^2 t^{3/2}}\,\exp\!\left(-\frac{(x-\xi)^2}{4a^2 t}\right)\mathrm{d}\xi.
$$

> **被积函数的由来**：
> $$
> \frac{\partial}{\partial x}\left[\frac{1}{2a\sqrt{\pi t}}\,e^{-(x-\xi)^2/(4a^2 t)}\right]
> = \frac{1}{2a\sqrt{\pi t}}\cdot e^{-(x-\xi)^2/(4a^2 t)}\cdot\left(-\frac{2(x-\xi)}{4a^2 t}\right)
> = \frac{-(x-\xi)}{4a^3\sqrt{\pi}\,t^{3/2}}\,e^{-(x-\xi)^2/(4a^2 t)}.
> $$
> 这就是课本中写出的形式。

现在对 $(x,t)\in\omega$ 估计被积函数的绝对值。因为 $|\varphi(\xi)| \leq M$，所以

$$
\left|\varphi(\xi)\,\frac{-(x-\xi)}{2a^2 t^{3/2}}\,e^{-(x-\xi)^2/(4a^2 t)}\right|
\leq \frac{M}{2a^2 t_1^{3/2}}\,|x-\xi|\,e^{-(x-\xi)^2/(4a^2 t_2)}.
$$

> **为什么可以这样控制？**
> - 系数 $t^{-3/2} \leq t_1^{-3/2}$（因为 $t \geq t_1$）；
> - 指数部分 $-\dfrac{(x-\xi)^2}{4a^2 t} \leq -\dfrac{(x-\xi)^2}{4a^2 t_2}$（因为 $t \leq t_2$，分母越大分数越小）。

因为 $x\in[x_0-r, x_0+r]$ 有界，当 $|\xi|$ 充分大时（具体地，$|\xi| \geq 2\max\{|x_0|+r, 1\}$），对所有 $x\in\omega$ 一致地有

$$
|x-\xi| \geq |\xi| - |x| \geq |\xi| - (|x_0|+r) \geq \frac{|\xi|}{2}.
$$

于是

$$
|x-\xi|\,e^{-(x-\xi)^2/(4a^2 t_2)} \leq |x-\xi|\,e^{-|\xi|^2/(16a^2 t_2)}.
$$

而 $|x-\xi| \leq |x| + |\xi| \leq (|x_0|+r) + |\xi| \leq C_\omega\,(1+|\xi|)$，因此存在常数 $C = C(\omega, a, M)$ 使得

$$
\left|\varphi(\xi)\,\frac{-(x-\xi)}{2a^2 t^{3/2}}\,e^{-(x-\xi)^2/(4a^2 t)}\right|
\leq C\,(1+|\xi|)\,e^{-|\xi|^2/(16a^2 t_2)},
\qquad \forall\,(x,t)\in\omega.
$$

右端与 $(x,t)$ 无关，且属于 $L^1(\mathbb{R})$（因为 Gauss 衰减压制多项式增长）。

**Step 3：由 Weierstrass M-判别法得局部一致收敛**

因此

$$
\int_{-\infty}^{\infty} \varphi(\xi)\,\frac{-(x-\xi)}{2a^2 t^{3/2}}\,e^{-(x-\xi)^2/(4a^2 t)}\,\mathrm{d}\xi
$$

在 $\omega$ 上关于 $(x,t)$ **一致收敛**。由积分号下求导定理，

$$
\frac{\partial u}{\partial x}(x,t) = \int_{-\infty}^{\infty} \frac{\partial G}{\partial x}(x-\xi,t)\,\varphi(\xi)\,\mathrm{d}\xi,
\qquad \forall\,(x,t)\in\omega.
$$

**Step 4：由 $P_0$ 的任意性推广到整个区域**

因为 $P_0 = (x_0, t_0)$ 是 $\mathbb{R}\times(0,\infty)$ 中任意一点，所以对每个点都存在这样的邻域。所有这样的邻域覆盖了整个 $\mathbb{R}\times(0,\infty)$，因此 $u_x$ 在整个区域上成立。

> **课本表述 vs 讲义表述**
> | | 课本 | 讲义 |
> |:---|:---|:---|
> | 起点 | 固定一点 $P_0$，取它的有界邻域 $\omega$ | 任取一个紧集 $K$ |
> | 收敛类型 | 在 $\omega$ 上的一致收敛 | 在 $K$ 上的一致收敛 |
> | 推广方式 | 由于 $P_0$ 任意，覆盖整个区域 | 由于 $K$ 任意，覆盖整个区域 |
> | 等价性 | "局部一致收敛" $\Longleftrightarrow$ "紧集上一致收敛" | 直接 |
>
> 两者完全等价。课本的"有界邻域"更具体、更易画图；讲义的"紧集"更一般、更适合抽象论证。

**(vii) 对 $u_{xx}$ 和 $u_t$ 的类似处理**

- **$u_{xx}$**：对 $x$ 求二阶导后，被积函数形如
  $$
  \varphi(\xi)\cdot\frac{1}{t}\cdot P_2\!\left(\frac{x-\xi}{\sqrt{t}}\right)\cdot e^{-(x-\xi)^2/(4a^2 t)},
  $$
  其中 $P_2$ 是二次多项式。同样的局部控制可得一致收敛。

- **$u_t$**：利用 $\partial_t G = a^2 \partial_x^2 G$，直接转化为 $u_{xx}$ 的估计；或者显式计算
  $$
  \frac{\partial G}{\partial t}(x-\xi,t) = G(x-\xi,t)\cdot\left(-\frac{1}{2t} + \frac{(x-\xi)^2}{4a^2 t^2}\right),
  $$
  右端仍然是 $G$ 乘以关于 $\dfrac{x-\xi}{\sqrt{t}}$ 的多项式，可用同样的方法控制。

> **为什么教材只写了 $u_x$ 就停了？**：因为高阶导数的模式完全相同——每多求一次导，只会在前面多一个 $t^{-1/2}$ 因子和一个关于 $\dfrac{x-\xi}{\sqrt{t}}$ 的多项式因子。Gauss 衰减始终压制多项式增长，所以论证可以逐字重复。教材用"同理可证"省略了这些重复步骤。

> **为什么 $t>0$ 是必要的（课本视角）？**：取邻域 $\omega$ 时必须保证 $t_1 > 0$。如果 $t_0 = 0$，无论邻域多小都会包含 $t$ 任意接近 0 的点，此时 $t^{-3/2}$ 无界，无法构造一致控制函数。这就是课本强调"$\omega$ 完全包含在 $|t>0|$ 中"的原因。

---

### 3.2 补遗：$t\to 0^+$ 时的行为分析 —— 为什么一致收敛只能是"内闭"的

上面的证明反复强调 "$t > 0$"，并且控制函数中的常数 $A_k$ 依赖于所取紧集 $K$（或邻域 $\omega$）的下边界 $t_1 > 0$。下面定量分析 $t\to 0^+$ 时发生了什么。

**(a) 控制函数的常数如何依赖于 $t_1$**

回顾 §3.2 (ii) 中的估计 $(\ddagger)$：对 $k$ 阶 $x$ 导数，存在常数 $A_k$ 使得

$$
\left|\frac{\partial^k G}{\partial x^k}(x-\xi,t)\right| \leq A_k\,(1+|\xi|)^k\,e^{-|\xi|^2/(16a^2 t_2)}.
$$

这个常数 $A_k$ 实际上满足

$$
A_k \sim \frac{C_k}{t_1^{(k+1)/2}},
\qquad t_1\to 0^+.
$$

> **指数中的 $k$ 来源**：$(1+|\xi|)^k$ 来自 Hermite 多项式的多项式增长。
> **系数中的 $t_1^{-(k+1)/2}$ 来源**：
> - $G(x-\xi,t)$ 本身的系数 $t^{-1/2}$ 贡献一个 $t_1^{-1/2}$；
> - 每对 $x$ 求一次导产生一个因子 $(2a\sqrt{t})^{-1}$，$k$ 次导产生 $t^{-k/2}$；
> - 合起来是 $t^{-(k+1)/2}$。

因此当 $t_1\to 0^+$ 时，$A_k\to\infty$。也就是说：

> **控制函数本身可以找到一个与 $(x,t)$ 无关的可积上界，但这个上界的常数 $A_k$ 会随着我们越来越靠近 $t=0$ 而无限增大。**

**(b) 这是不是意味着积分发散？不是**

注意区分两个概念：

- **被积函数 $|\partial_x^k G(x-\xi,t)\,\varphi(\xi)|$ 本身**：对每个**固定**的 $(x,t)$（$t>0$），它作为 $\xi$ 的函数是可积的；
- **控制函数 $A_k(1+|\xi|)^k e^{-|\xi|^2/(16a^2t_2)}$ 中的常数 $A_k$**：它随 $t_1\to 0$ 趋于无穷，但这只是"控制得不够精细"，不等于被积函数不可积。

换句话说，对每个固定的 $t>0$，积分都收敛；但我们无法用**一个不依赖于 $t$ 的**可积函数来一致控制所有 $t\in(0,\delta)$ 上的被积函数。

**(c) 形式化表述：内闭一致收敛**

把上面的现象总结为一个标准术语：

> **定义（内闭一致收敛）**：称含参积分 $\int g(x,t,\xi)\,d\xi$ 在区域 $\mathbb{R}\times(0,\infty)$ 上**内闭一致收敛**，如果它在每一个紧子集 $K\subset\mathbb{R}\times(0,\infty)$ 上都一致收敛。

我们的证明实际上建立了：对任意 $k\geq 0$，

$$
\int_{-\infty}^{\infty} \frac{\partial^k G}{\partial x^k}(x-\xi,t)\,\varphi(\xi)\,d\xi
\quad\text{和}\quad
\int_{-\infty}^{\infty} \frac{\partial G}{\partial t}(x-\xi,t)\,\varphi(\xi)\,d\xi
$$

在 $\mathbb{R}\times(0,\infty)$ 上**内闭一致收敛**。

> **"内闭"二字的关键含义**：收敛性在远离边界的闭子集上是"一致"的，但不能推广到包含边界 $t=0$ 的闭集上。

**(d) 为什么不能包含 $t=0$**

假设我们试图把紧集取为

$$
K = [x_1, x_2] \times [0, t_2],
$$

这就包含了 $t=0$ 边界。此时 $t_1 = 0$，控制函数中的 $t_1^{-(k+1)/2}$ 发散，上述估计失效。

> **数学后果**：在 $t=0$ 处，$u(x,t)$ 可能无法对 $t$ 求偏导。事实上，如果初始数据 $\varphi$ 只是连续有界，$u_t(x,0)$ 通常不存在。我们只能验证 $u(x,t)\to\varphi(x_0)$ 当 $t\to 0^+$，而不能在 $t=0$ 处逐项求导。

**(e) 定量看 $t\to 0^+$ 时热核的"集中-爆炸"竞争**

热核 $G(x-\xi,t)$ 在 $t\to 0^+$ 时有两个相互竞争的趋势：

1. **集中性**：Gauss 函数 $e^{-(x-\xi)^2/(4a^2t)}$ 的宽度 $\sim \sqrt{t}\to 0$，越来越像 $\delta(x-\xi)$；
2. **高度爆炸**：峰值 $G(0,t) = \dfrac{1}{2a\sqrt{\pi t}}\to\infty$。

对 $u$ 本身，这两个效应恰好抵消（归一性）：$\int G\,d\xi = 1$。

但对导数 $\partial_x^k G$，高度爆炸被额外的 $t^{-k/2}$ 因子进一步放大，使得**导数的峰值**按 $t^{-(k+1)/2}$ 增长。虽然它仍然保持总积分有限（因为支撑宽度 $\sim\sqrt{t}$），但无法用与 $t$ 无关的可积函数来一致控制。

> **物理直观**：$t\to 0^+$ 时，初始温度分布 $\varphi$ 越尖锐的地方，温度梯度越大。如果 $\varphi$ 本身有尖角或间断，热流在 $t=0$ 处会瞬间无限大，$u_t$ 不存在。

**(f) 与初始条件验证的关系**

§3.3 验证的是

$$
\lim_{t\to 0^+, x\to x_0} u(x,t) = \varphi(x_0),
$$

这是一个**连续性**结论，不是**可微性**结论。内闭一致收敛足以保证 $t>0$ 时的可微性，但 $t=0$ 处的连续性需要用近似单位元的论证单独处理。

> **这就是为什么 §3.2 和 §3.3 需要分开**：
> - §3.2 处理 $t>0$：内闭一致收敛 + 积分号下求导；
> - §3.3 处理 $t\to 0^+$：近似单位元 + 连续性。

**(g) 小结**

| 区域 | 性质 |
|:---:|:---|
| $t > 0$（任意紧子集） | 积分号下可求任意阶导，内闭一致收敛 |
| $t\to 0^+$ | 解 $u$ 连续趋于初值 $\varphi$，但导数不一定存在 |
| $t=0$ | 不能逐项求导，控制函数失效 |

> **一句话**：取邻域 $\omega$ 或紧集 $K$ 时要求 $t_1 > 0$，本质是要求区域**内闭于** $\{t>0\}$。这保证了我们远离 $t=0$ 这个奇点，从而热核导数的"高度爆炸"可以被控制。

---

### 3.2 补遗之二：局部一致收敛 $\to$ 紧集一致收敛 $\to$ 全局逐点 —— 有限覆盖与紧穷尽

前面我们用两种等价方式论证了积分号下求导的合法性：
- **讲义思路**：直接对任意紧集 $K=[x_1,x_2]\times[t_1,t_2]$ 构造控制函数；
- **课本思路**：对每个点取有界邻域 $\omega$，证明局部一致收敛。

这一节把这两种思路纳入同一个分析学框架，说明**有限覆盖定理**和**紧穷尽**在这个框架中的真实作用。

#### (a) 有限覆盖定理的真实作用：不是"拼"全局等式

一个常见的误解是：有限覆盖定理用来把"每个局部邻域内的等式"拼成"全局等式"。其实不然。

**积分号下求导的结论是逐点的**：在一点 $(t_0,x_0)$ 处，

$$
\frac{\partial u}{\partial t}(t_0,x_0) = \int_{-\infty}^{\infty} \frac{\partial G}{\partial t}(t_0,x_0-\xi)\,\varphi(\xi)\,d\xi.
$$

如果已知对每个 $(t_0,x_0)\in\Omega=\mathbb{R}\times(0,\infty)$，都存在一个邻域 $\omega_{(t_0,x_0)}$ 使得上述等式在该邻域内成立，那么由 $(t_0,x_0)$ 的任意性，等式在整个 $\Omega$ 上成立——**这一步完全不需要有限覆盖定理**。

> 为什么？因为"等式在某点成立"是逐点命题。每个点都有邻域保证它成立，那每个点都成立。没有覆盖问题。

#### (b) 有限覆盖定理真正用在哪里：紧集上的一致收敛

真正需要有限覆盖的是**一致收敛**这个命题。

考虑差商

$$
D_h(t,x) := \frac{u(t+h,x)-u(t,x)}{h}.
$$

积分号下求导定理的一个常见版本要求：$D_h(t,x)$ 在 $(t,x)$ 的某个邻域内**一致收敛**到 $\displaystyle\int \partial_t G_t\cdot\varphi\,d\xi$。

如果我们只有"每个点处存在邻域，使得差商在该邻域内一致收敛"，要把它升级成"在整个紧集 $K$ 上一致收敛"，就需要有限覆盖定理：

1. 对每个 $P\in K$，取邻域 $\omega_P$，使得 $D_h\rightrightarrows \int\partial_t G_t\cdot\varphi$ 在 $\omega_P$ 上一致；
2. $\{\omega_P\}_{P\in K}$ 是 $K$ 的开覆盖；
3. 因为 $K$ 紧，由 **Heine-Borel 定理**，存在有限子覆盖 $\omega_{P_1},\ldots,\omega_{P_N}$；
4. 有限个一致收敛的并仍然一致收敛：对任意 $\varepsilon>0$，取这 $N$ 个邻域中对应的 $h$ 阈值的最小者，即可保证在 $K$ 上一致；
5. 因此 $D_h\rightrightarrows \int\partial_t G_t\cdot\varphi$ 在 $K$ 上一致。

> **关键区别**：
> - 证明"逐点等式成立" $\Rightarrow$ 不需要有限覆盖；
> - 证明"紧集上一致收敛" $\Rightarrow$ 从点邻域出发时需要有限覆盖。

#### (c) 紧穷尽（exhaustion by compact sets）与全局化

一旦有了"在每个紧集 $K$ 上一致收敛"，如何得到"在整个 $\Omega$ 上逐点成立"？答案是**紧穷尽**。

取一列紧集

$$
K_n = \left[\frac{1}{n}, n\right] \times [-n, n],
\qquad n=1,2,3,\ldots
$$

则

$$
K_1 \subset K_2 \subset K_3 \subset \cdots,\qquad \bigcup_{n=1}^{\infty} K_n = \Omega = \mathbb{R}\times(0,\infty).
$$

对每个 $K_n$，已经证明 $u_t = a^2 u_{xx}$ 在 $K_n$ 上一致成立。现在任取 $(t,x)\in\Omega$：

- 因为 $t>0$ 且 $x$ 有限，存在 $N$ 充分大使得 $(t,x)\in K_N$（例如取 $N>\max\{1/t, |x|\}$）；
- 既然在 $K_N$ 上等式成立，自然在 $(t,x)$ 处成立；
- 由 $(t,x)$ 的任意性，等式在整个 $\Omega$ 上逐点成立。

> **紧穷尽的作用**：把"任意紧集上的结论"转化为"全区域上的逐点结论"。这不需要有限覆盖定理，只需要 $K_n$ 单调递增并趋于全空间。

#### (d) 讲义为什么可以"跳过"有限覆盖

讲义 §3.2 (ii) 直接取

$$
K = [x_1, x_2] \times [t_1, t_2],
$$

然后一次性构造出控制函数。这相当于**直接证明"在某个具体紧集上一致收敛"**，而不需要先取点邻域再用有限覆盖合并。

这是可行的，因为：

1. 矩形是最简单的紧集，边界明确，可以直接写出 $x$ 和 $t$ 的上下界；
2. 热核的显式结构足够好，直接估计就能得到一个统一的控制函数。

> **打一个比方**：有限覆盖定理是"把无穷多个小区间粘成一个大区间"。讲义直接拿了一个大区间来用，所以不需要粘；但如果你没有大区间，只有一堆小区间，那就必须粘。

#### (e) 三种论证路径的对比

| 路径 | 步骤 | 是否用到有限覆盖 |
|:---:|:---|:---:|
| **讲义路径** | 直接对任意矩形 $K$ 构造控制函数 $\Rightarrow$ 紧集上一致收敛 $\Rightarrow$ 紧穷尽全局化 | 否 |
| **课本路径** | 每点取邻域 $\Rightarrow$ 局部一致收敛 $\Rightarrow$ 有限覆盖得紧集上一致收敛 $\Rightarrow$ 紧穷尽全局化 | 是 |
| **最抽象路径** | 每点取邻域 $\Rightarrow$ 仅得逐点收敛/可导 $\Rightarrow$ 由点任意性直接得全局等式 | 否 |

#### (f) 一个容易混淆的地方："内闭一致收敛"的两种实现

"内闭一致收敛"定义为：在每个紧子集上一致收敛。实现它有两种方式：

1. **直接控制**：对任意给定的紧集（如矩形）直接给控制函数（讲义做法）；
2. **局部到紧集**：先证明每点有邻域一致收敛，再用有限覆盖合并到任意紧集（标准分析做法）。

两者等价，但适用场景不同：

- 被积函数结构简单、能显式估计时 $\Rightarrow$ 直接控制更简洁；
- 被积函数复杂、只能局部估计时 $\Rightarrow$ 有限覆盖是必要工具。

#### (g) 回到热核：有限覆盖定理的"隐性"存在

虽然讲义没有显式调用有限覆盖定理，但以下事实的根基仍与它有关：

- **Heine-Borel 定理**：$\mathbb{R}^n$ 中的紧集等价于有界闭集。讲义写"$K=[x_1,x_2]\times[t_1,t_2]$ 是紧集"时，已经在用这个等价性。
- **紧集上连续函数的性质**：例如"闭区间上连续函数必有界"，其证明通常用到有限覆盖定理。讲义中"$G$ 及其导数在 $K$ 上有界"这一事实，深层依赖于此。

所以严格说：

> 讲义的显式计算没有使用有限覆盖定理，但它所依赖的"紧集 = 有界闭集"以及"紧集上连续函数有界"等结论，其证明离不开有限覆盖定理。

---

## 附录 C：Hermite 多项式及其关键性质

在 §3.2 的一致收敛证明中，我们用到了 Hermite 多项式 $H_k(s)$ 来控制高斯核 $G(x-\xi,t)$ 的高阶导数。这里系统补充 Hermite 多项式的定义与性质，便于自学时参考。

### C.1 定义

**Hermite 多项式** $H_k(s)$（$k = 0,1,2,\ldots$）是一类经典的正交多项式。它有多种等价定义方式：

**(1) Rodrigues 公式（Rodrigues' formula）**

$$
H_k(s) = (-1)^k\,e^{s^2}\,\frac{\mathrm{d}^k}{\mathrm{d}s^k}\left(e^{-s^2}\right).
\tag{C.1}
$$

**(2) 生成函数（generating function）**

$$
e^{2st - t^2} = \sum_{k=0}^{\infty} \frac{H_k(s)}{k!}\,t^k.
\tag{C.2}
$$

**(3) 显式公式**

$$
H_k(s) = k!\,\sum_{m=0}^{\lfloor k/2\rfloor} \frac{(-1)^m}{m!\,(k-2m)!}\,(2s)^{k-2m}.
\tag{C.3}
$$

> **验证定义等价性**：从 Rodrigues 公式出发，可以直接计算前几个：
> - $H_0(s) = e^{s^2}\cdot e^{-s^2} = 1$；
> - $H_1(s) = -e^{s^2}\cdot\dfrac{\mathrm{d}}{\mathrm{d}s}(e^{-s^2}) = -e^{s^2}\cdot(-2s e^{-s^2}) = 2s$；
> - $H_2(s) = e^{s^2}\cdot\dfrac{\mathrm{d}^2}{\mathrm{d}s^2}(e^{-s^2}) = e^{s^2}\cdot(4s^2 - 2)\,e^{-s^2} = 4s^2 - 2$.
>
> 注意：不同文献对 Hermite 多项式的**归一化约定**不同。我们这里采用的是**物理学家约定**，前几项为 $H_0=1$, $H_1=2s$, $H_2=4s^2-2$。概率论中常用的"概率学家约定"会相差一个因子 $2^{k/2}$。

### C.2 与 Gauss 函数导数的关系

Hermite 多项式之所以出现在 §3.2 中，是因为它是 Gauss 函数 $e^{-s^2}$ 的高阶导数。具体地，对一元 Gauss 核

$$
\Phi(s) = \frac{1}{\sqrt{2\pi}\,\sigma}\,e^{-s^2/(2\sigma^2)},
$$

其 $k$ 阶导数可以写成 $\Phi(s)$ 乘以某个 $k$ 次多项式（即 Hermite 多项式的变形）。

在我们的 Poisson 核中，$G(x-\xi,t)$ 的自变量是 $s = \dfrac{x-\xi}{2a\sqrt{t}}$，因此

$$
\frac{\partial^k G}{\partial x^k}(x-\xi,t) = G(x-\xi,t)\cdot\frac{1}{(2a^2 t)^{k/2}}\,H_k\!\left(\frac{x-\xi}{2a\sqrt{t}}\right).
$$

这就是 §3.2 中 $(\star\star)$ 式的来源。

> **推导**：令 $s = \dfrac{x-\xi}{2a\sqrt{t}}$，则 $G(x-\xi,t) = C(t)\,e^{-s^2}$，其中 $C(t) = \dfrac{1}{2a\sqrt{\pi t}}$。对 $x$ 求导时，每次产生一个因子 $\dfrac{\partial s}{\partial x} = \dfrac{1}{2a\sqrt{t}}$。因此
> $$
> \frac{\partial^k}{\partial x^k}\bigl[e^{-s^2}\bigr] = \left(\frac{1}{2a\sqrt{t}}\right)^k \frac{\mathrm{d}^k}{\mathrm{d}s^k}\bigl[e^{-s^2}\bigr]
> = \left(\frac{1}{2a\sqrt{t}}\right)^k (-1)^k H_k(s)\,e^{-s^2}.
> $$
> 代入 $C(t)$ 的系数后，整理即得 $(\star\star)$ 式。

### C.3 正交性

Hermite 多项式在加权空间 $L^2(\mathbb{R}, e^{-s^2}\,\mathrm{d}s)$ 上正交：

$$
\int_{-\infty}^{\infty} H_m(s)\,H_n(s)\,e^{-s^2}\,\mathrm{d}s = \sqrt{\pi}\,2^n n!\,\delta_{mn}.
\tag{C.4}
$$

> **物理意义**：在量子力学中，谐振子的能量本征函数正是 $H_n(s)\,e^{-s^2/2}$，正交性对应不同能级本征态的正交性。

### C.4 递推关系与微分关系

三条基本递推关系：

**(1) 三项递推**

$$
H_{n+1}(s) = 2s\,H_n(s) - 2n\,H_{n-1}(s),\qquad n\geq 1.
\tag{C.5}
$$

**(2) 微分关系**

$$
H_n'(s) = 2n\,H_{n-1}(s).
\tag{C.6}
**

**(3) 加权微分关系**

$$
\frac{\mathrm{d}}{\mathrm{d}s}\bigl[e^{-s^2}H_n(s)\bigr] = -e^{-s^2}H_{n+1}(s).
\tag{C.7}
$$

> **关系 (C.7) 的证明**：用乘积法则，
> $$
> \frac{\mathrm{d}}{\mathrm{d}s}\bigl[e^{-s^2}H_n(s)\bigr] = -2s e^{-s^2}H_n(s) + e^{-s^2}H_n'(s)
> = e^{-s^2}\bigl[-2s H_n(s) + 2n H_{n-1}(s)\bigr]
> = -e^{-s^2}H_{n+1}(s),
> $$
> 最后一步用到递推关系 (C.5) 的变形 $H_{n+1} = 2s H_n - 2n H_{n-1}$。

### C.5 增长性

Hermite 多项式 $H_n(s)$ 是 $s$ 的 $n$ 次多项式，因此存在常数 $C_n > 0$ 使得

$$
|H_n(s)| \leq C_n\,(1+|s|)^n,\qquad \forall s\in\mathbb{R}.
\tag{C.8}
$$

> **更精细的渐近**：当 $|s|\to\infty$ 时，$H_n(s) \sim (2s)^n$。因此 $H_n$ 的增长是多项式阶的，与 Gauss 衰减 $e^{-s^2}$ 结合后总是可积的。

### C.6 与 Fourier 变换的联系

Hermite 多项式乘以 Gauss 函数 $H_n(s)\,e^{-s^2/2}$ 是**Fourier 变换的本征函数**：

$$
\mathcal{F}\!\left[H_n(s)\,e^{-s^2/2}\right](\lambda) = (-i)^n\,H_n(\lambda)\,e^{-\lambda^2/2}.
\tag{C.9}
$$

> **意义**：这说明 Gauss 函数 $e^{-s^2/2}$ 连同它的"Hermite 调制"构成 Fourier 变换的一组完备正交基。这个结论在量子力学（谐振子）、信号处理（Gabor 分析）和热核估计中都有重要应用。

### C.7 为什么 §3.2 需要 Hermite 多项式？

回到一致收敛证明：我们要控制

$$
\left|\frac{\partial^k G}{\partial x^k}(x-\xi,t)\,\varphi(\xi)\right|.
$$

由 $(\star\star)$ 式，它等于

$$
G(x-\xi,t)\cdot\frac{1}{(2a^2 t)^{k/2}}\cdot\left|H_k\!\left(\frac{x-\xi}{2a\sqrt{t}}\right)\right|\cdot|\varphi(\xi)|.
$$

- $G(x-\xi,t)$ 给出 Gauss 衰减；
- $H_k$ 给出多项式增长；
- $t\in[t_1,t_2]$ 给出系数的有界性。

多项式增长被 Gauss 衰减压制，因此整体可积。这就是 §3.2 中控制函数构造的核心。

### C.8 小结

| 性质 | 公式 |
|:---:|:---|
| Rodrigues 公式 | $H_k(s) = (-1)^k e^{s^2} \dfrac{\mathrm{d}^k}{\mathrm{d}s^k}(e^{-s^2})$ |
| 生成函数 | $e^{2st-t^2} = \sum \dfrac{H_k(s)}{k!}t^k$ |
| 正交性 | $\int H_m H_n e^{-s^2}\,\mathrm{d}s = \sqrt{\pi}\,2^n n!\,\delta_{mn}$ |
| 递推 | $H_{n+1} = 2s H_n - 2n H_{n-1}$ |
| 微分 | $H_n' = 2n H_{n-1}$ |
| 增长性 | $|H_n(s)| \leq C_n(1+|s|)^n$ |

---

### 3.3 解满足初始条件

**目标**：证明

$$
\lim_{\\substack{t\to 0^+\\x\to x_0}} u(x,t) = \varphi(x_0).
$$

这是 Cauchy 问题 (3.17)–(3.18) 的第二个验证。教材 p.61 的论证看似繁琐，但其核心思想非常清晰：把积分区间按变量 $\zeta$ 分成**近场**（$|\zeta|\leq N$）和**远场**（$|\zeta|>N$）两部分，分别估计。下面完全按教材思路展开，并突出这一分解的动机。

#### (a) 化归为标准形式

在 Poisson 公式 (3.22) 中作变量替换

$$
\zeta = \frac{\xi - x}{2a\sqrt{t}},\qquad \xi = x + 2a\sqrt{t}\,\zeta,\qquad \mathrm{d}\xi = 2a\sqrt{t}\,\mathrm{d}\zeta.
$$

则

$$
u(x, t) = \frac{1}{\sqrt{\pi}}\int_{-\infty}^{\infty}\varphi(x + 2a\sqrt{t}\,\zeta)\,e^{-\zeta^2}\,\mathrm{d}\zeta.
\tag{3.31}
$$

> **这个换元把问题标准化**：Poisson 核的宽度 $\sim\sqrt{t}$ 被换元到固定的 Gauss 权 $e^{-\zeta^2}$ 上，$t$ 的影响只留在被积函数的位移 $2a\sqrt{t}\,\zeta$ 中。当 $t\to 0^+$ 时，这个位移趋于 0。

同时，由 Gauss 积分的归一性，

$$
\varphi(x_0) = \frac{1}{\sqrt{\pi}}\int_{-\infty}^{\infty}\varphi(x_0)\,e^{-\zeta^2}\,\mathrm{d}\zeta.
$$

两式相减得

$$
u(x, t) - \varphi(x_0) = \frac{1}{\sqrt{\pi}}\int_{-\infty}^{\infty}\bigl[\varphi(x + 2a\sqrt{t}\,\zeta) - \varphi(x_0)\bigr]\,e^{-\zeta^2}\,\mathrm{d}\zeta.
\tag{3.32}
$$

#### (b) "近场-远场"分解的动机

我们要证明 (3.32) 右端的积分趋于 0。困难在于：

- 当 $|\zeta|$ **很大**时，自变量 $x + 2a\sqrt{t}\,\zeta$ 可能远离 $x_0$，因此 $|\varphi(x + 2a\sqrt{t}\,\zeta) - \varphi(x_0)|$ 不一定小；
- 但 $|\zeta|$ 很大时，$e^{-\zeta^2}$ 衰减得极快，这部分对积分的贡献可以压得很小。

相反：

- 当 $|\zeta|$ **很小**时，$e^{-\zeta^2}$ 接近 1，权重很大；
- 但此时 $x + 2a\sqrt{t}\,\zeta$ 接近 $x$（从而接近 $x_0$，只要 $x\to x_0$），由 $\varphi$ 的连续性，$|\varphi(x + 2a\sqrt{t}\,\zeta) - \varphi(x_0)|$ 可以很小。

因此自然的策略是：

> **把积分切成 $|\zeta|\leq N$（近场）和 $|\zeta|>N$（远场）两部分。近场用连续性控制差值，远场用 Gauss 衰减控制权重。**

#### (c) 第一步：控制远场（与 $t$ 无关）

设 $|\varphi(x)|\leq M$（$\varphi$ 有界）。对任意给定的 $\varepsilon>0$，取 $N>0$ 充分大，使得

$$
\frac{1}{\sqrt{\pi}}\int_{N}^{\infty} e^{-\zeta^2}\,\mathrm{d}\zeta \leq \frac{\varepsilon}{6M},
\qquad
\frac{1}{\sqrt{\pi}}\int_{-\infty}^{-N} e^{-\zeta^2}\,\mathrm{d}\zeta \leq \frac{\varepsilon}{6M}.
\tag{3.33}
$$

> **为什么可以这样取？**：因为 $\displaystyle\int_{-\infty}^{\infty} e^{-\zeta^2}\,\mathrm{d}\zeta = \sqrt{\pi}$，所以两端尾部的积分可以任意小。注意：**$N$ 的选取只依赖于 $\varepsilon$ 和 $M$，与 $t$ 和 $x$ 无关。**

于是远场的贡献被控制为

$$
\frac{1}{\sqrt{\pi}}\int_{|\zeta|>N} |\varphi(x + 2a\sqrt{t}\,\zeta) - \varphi(x_0)|\,e^{-\zeta^2}\,\mathrm{d}\zeta
\leq \frac{1}{\sqrt{\pi}}\int_{|\zeta|>N} 2M\,e^{-\zeta^2}\,\mathrm{d}\zeta
\leq 4M\cdot\frac{\varepsilon}{6M} = \frac{2\varepsilon}{3}.
\tag{3.34}
$$

> **关键**：远场估计与 $t$、$x$ 无关。一旦 $N$ 固定，无论 $t$ 多小、$x$ 在哪里，远场贡献都不超过 $\dfrac{2\varepsilon}{3}$。

#### (d) 第二步：控制近场（用连续性）

固定上述 $N$。由于 $\varphi$ 在 $x_0$ 处连续，对 $\varepsilon/3>0$，存在 $\delta>0$ 使得

$$
|y - x_0| \leq \delta \;\Longrightarrow\; |\varphi(y) - \varphi(x_0)| \leq \frac{\varepsilon}{3}.
\tag{3.35}
$$

现在取 $|x - x_0| \leq \delta/2$，并取 $0 < t \leq t_0$，其中 $t_0$ 满足

$$
2a\sqrt{t_0}\,N \leq \frac{\delta}{2}.
$$

则对任意 $|\zeta| \leq N$，有

$$
|x + 2a\sqrt{t}\,\zeta - x_0|
\leq |x - x_0| + 2a\sqrt{t}\,|\zeta|
\leq \frac{\delta}{2} + \frac{\delta}{2} = \delta.
$$

因此由 (3.35)，

$$
|\varphi(x + 2a\sqrt{t}\,\zeta) - \varphi(x_0)| \leq \frac{\varepsilon}{3},\qquad \forall\,|\zeta|\leq N.
\tag{3.36}
$$

> **近场的几何意义**：$|\zeta|\leq N$ 对应原变量中 $|\xi - x| \leq 2a\sqrt{t}\,N$。当 $t\to 0^+$ 时，这个区间宽度趋于 0，因此只要 $x$ 接近 $x_0$，区间内所有点都接近 $x_0$，连续性生效。

于是近场的贡献为

$$
\frac{1}{\sqrt{\pi}}\int_{-N}^{N} |\varphi(x + 2a\sqrt{t}\,\zeta) - \varphi(x_0)|\,e^{-\zeta^2}\,\mathrm{d}\zeta
\leq \frac{\varepsilon}{3}\cdot\frac{1}{\sqrt{\pi}}\int_{-N}^{N} e^{-\zeta^2}\,\mathrm{d}\zeta
\leq \frac{\varepsilon}{3}\cdot\frac{1}{\sqrt{\pi}}\int_{-\infty}^{\infty} e^{-\zeta^2}\,\mathrm{d}\zeta
= \frac{\varepsilon}{3}.
\tag{3.37}
$$

#### (e) 综合近场与远场

把 (3.34) 和 (3.37) 代入 (3.32)：

$$
\begin{aligned}
|u(x,t) - \varphi(x_0)|
&\leq \frac{1}{\sqrt{\pi}}\int_{-N}^{N} |\varphi(x + 2a\sqrt{t}\,\zeta) - \varphi(x_0)|\,e^{-\zeta^2}\,\mathrm{d}\zeta \\
&\quad + \frac{1}{\sqrt{\pi}}\int_{|\zeta|>N} |\varphi(x + 2a\sqrt{t}\,\zeta) - \varphi(x_0)|\,e^{-\zeta^2}\,\mathrm{d}\zeta \\
&\leq \frac{\varepsilon}{3} + \frac{2\varepsilon}{3} = \varepsilon.
\end{aligned}
$$

因此，对任意 $\varepsilon>0$，存在 $\delta>0$ 和 $t_0>0$（实际上可以取同一个 $\delta$），使得当 $|x-x_0|\leq\delta/2$ 且 $0<t\leq t_0$ 时，

$$
|u(x,t) - \varphi(x_0)| \leq \varepsilon.
$$

即

$$
\boxed{\;\lim_{\\substack{t\to 0^+\\x\to x_0}} u(x,t) = \varphi(x_0).\;}
$$

#### (f) 教材公式的对应

教材 p.61 写出的估计正是：

$$
|u(x,t)-\varphi(x_0)|
\leq \frac{\varepsilon}{3}\cdot\frac{1}{\sqrt{\pi}}\int_{-N}^{N} e^{-\zeta^2}\,\mathrm{d}\zeta
+ \frac{2M}{\sqrt{\pi}}\int_{-\infty}^{-N} e^{-\zeta^2}\,\mathrm{d}\zeta
+ \frac{2M}{\sqrt{\pi}}\int_{N}^{\infty} e^{-\zeta^2}\,\mathrm{d}\zeta
\leq \varepsilon.
$$

这里：
- 第一项对应**近场** $[-N,N]$，由连续性控制；
- 后两项对应**远场** $(-\infty,-N)\cup(N,\infty)$，由 Gauss 衰减控制。

#### (g) 关键思想：近似单位元

Poisson 公式 (3.22) 的求和权

$$
\frac{1}{2a\sqrt{\pi t}}\,e^{-(x-\xi)^2/(4a^2 t)}
$$

是一个**近似单位元**（approximate identity）。随着 $t\to 0^+$：

1. **集中性**：权函数集中在 $\xi = x$ 附近，有效宽度 $\sim \sqrt{t}\to 0$；
2. **归一性**：总积分等于 1（见 §3.1）；
3. **非负性**：权函数处处非负。

> **近场-远场分解正是近似单位元性质的直接体现**：
> - 近场 $|\zeta|\leq N$ 对应"有效支撑"内的点，权重大，但 $\varphi$ 值接近 $\varphi(x_0)$；
> - 远场 $|\zeta|>N$ 对应"有效支撑"外的点，权重被 $e^{-\zeta^2}$ 压低，即使 $\varphi$ 值差再大也不影响整体。

#### (h) 为什么只能得到连续性，不能得到一致收敛到 $u_t$？

注意这里的结论只是 $u(x,t)\to\varphi(x_0)$，即 $u$ 在 $t=0$ 处**连续**。我们没有也不能证明

$$
\frac{\partial u}{\partial t}(x,t) \to \text{某极限}\quad (t\to 0^+),
$$

因为 $\varphi$ 只是连续有界，未必可微。这正是 §3.2 补遗中强调 "$t>0$ 是必要的"的原因：积分号下求导在 $t=0$ 处失效，但连续性可以通过近似单位元论证得到。

---

## 4. Poisson 核与热核

### 4.1 Poisson 核的定义

Poisson 公式 (3.22) 中的核函数

$$
K(x - \xi, t) = \frac{1}{2a\sqrt{\pi t}}\,\exp\!\left(-\frac{(x-\xi)^2}{4a^2 t}\right),\qquad t > 0,
$$

称为**热核**（heat kernel）或 **Poisson 核**（Poisson kernel）。式 (3.22) 称为 **Poisson 积分**。

> **术语说明**：在偏微分方程文献中，更常见的名字是"热核"；"Poisson 核"这个称呼源自复分析中上半平面的调和函数表示（Poisson 积分公式），形式上有相似之处。

### 4.2 热核的基本性质

把 $a = 1$（归一化）以便讨论一般性质。设

$$
K(x, t) = \frac{1}{2\sqrt{\pi t}}\,e^{-x^2/(4t)},\quad t > 0.
$$

性质 1：**归一性**

$$
\int_{-\infty}^{\infty} K(x, t)\,\mathrm{d}x = 1.
$$

> **证明**：直接计算
> $$
> \int_{-\infty}^{\infty} K(x, t)\,\mathrm{d}x = \frac{1}{2\sqrt{\pi t}}\int_{-\infty}^{\infty} e^{-x^2/(4t)}\,\mathrm{d}x
> = \frac{1}{2\sqrt{\pi t}}\cdot 2\sqrt{\pi t} = 1. \quad\blacksquare
> $$

性质 2：**奇对称性**

$$
K(-x, t) = K(x, t).
$$

性质 3：**奇点处的"$\delta$-序列"行为**

对任何有界连续函数 $\varphi$，

$$
\lim_{t\to 0^+}\int_{-\infty}^{\infty} K(x - \xi, t)\,\varphi(\xi)\,\mathrm{d}\xi = \varphi(x).
$$

> **直观解释**：当 $t\to 0^+$ 时，$K(\cdot, t)$ 越来越集中（宽度 $\sim \sqrt{t}\to 0$）且总质量守恒（归一性），因此卷积趋于 $\varphi(x)$ 本身。

性质 4：**满足热方程**

$$
\frac{\partial K}{\partial t} = \frac{\partial^2 K}{\partial x^2},\qquad t > 0.
$$

> **已在 §3.2 中验证。**

性质 5：**非负性**

$$
K(x, t) \geq 0,\quad \forall x\in\mathbb{R},\; t > 0.
$$

### 4.3 与波动方程 d'Alembert 公式的对比

| | 波动方程 (d'Alembert) | 热传导方程 (Poisson) |
|:---:|:---|:---|
| 解的形式 | $\frac{1}{2}[\varphi(x+at)+\varphi(x-at)] + \frac{1}{2a}\int_{x-at}^{x+at}\psi(\xi)\,\mathrm{d}\xi$ | $\frac{1}{2a\sqrt{\pi t}}\displaystyle\int_{-\infty}^{\infty}\varphi(\xi)\,e^{-(x-\xi)^2/(4a^2 t)}\,\mathrm{d}\xi$ |
| 影响范围 | 有限区间 $[x-at, x+at]$ | 全空间 $(-\infty,\infty)$ |
| 核函数 | $\frac{1}{2}[\delta(x+at)+\delta(x-at)]$ | $\frac{1}{2a\sqrt{\pi t}}e^{-(x-\xi)^2/(4a^2 t)}$ |
| 传播速度 | 有限（$a$） | 无限（Gauss 核无处不在） |
| 平滑性 | 保持原函数光滑性 | 立即变为 $C^\infty$（**强平滑效应**） |
| 可逆性 | 可逆（能量守恒） | 不可逆（$t\to 0$ 极限丢失高频） |

> **"强平滑效应"的物理意义**：哪怕初始温度 $\varphi(x)$ 只是有界连续，Poisson 公式 (3.22) 给出的 $u(x,t)$ 在 $t > 0$ 时是 $C^\infty$ 的（甚至解析）。这意味着**热传导过程天然地"磨光"了初始数据**——物理上，热扩散把任何"锐利的温度梯度"迅速抹平。
>
> 与此对比，d'Alembert 公式**保持** $\varphi$ 的光滑性：$\varphi$ 连续，则 $u$ 连续；$\varphi\in C^k$，则 $u\in C^k$。

---

## 5. 多维情形的 Poisson 公式

完全类似地，对**多维**热传导方程

$$
\begin{cases}
\dfrac{\partial u}{\partial t} = a^2\Delta u + f(\boldsymbol{x}, t), & \boldsymbol{x}\in\mathbb{R}^n,\; t > 0, \\[6pt]
u(\boldsymbol{x}, 0) = \varphi(\boldsymbol{x}),
\end{cases}
$$

多元 Fourier 变换给出齐次解

$$
u(\boldsymbol{x}, t) = \frac{1}{(2a\sqrt{\pi t})^n}\int_{\mathbb{R}^n}\varphi(\boldsymbol{\xi})\,\exp\!\left(-\frac{|\boldsymbol{x} - \boldsymbol{\xi}|^2}{4a^2 t}\right)\mathrm{d}\boldsymbol{\xi}.
\tag{3.22'}
$$

> **推导**：$n$ 维 Fourier 变换定义为
> $$
> \mathcal{F}[\varphi](\boldsymbol{\lambda}) = \int_{\mathbb{R}^n} \varphi(\boldsymbol{x})\,e^{i\boldsymbol{\lambda}\cdot\boldsymbol{x}}\,\mathrm{d}\boldsymbol{x}.
> $$
> 对方程 $\partial_t u = a^2 \Delta u$ 两边取 $\mathcal{F}$，得
> $$
> \frac{\partial \widetilde{u}}{\partial t} = -a^2 |\boldsymbol{\lambda}|^2 \widetilde{u},
> $$
> 解为 $\widetilde{u}(\boldsymbol{\lambda}, t) = \widetilde{\varphi}(\boldsymbol{\lambda})\,e^{-a^2 |\boldsymbol{\lambda}|^2 t}$。然后对每个分量独立做一维 Gauss 积分，乘起来得到 $(2a\sqrt{\pi t})^{-n}$ 的系数。

> **维数效应**：高维热核的归一化系数随维数 $n$ 指数衰减 $(2a\sqrt{\pi t})^{-n}$。这意味着同样大小的初始温度脉冲，在更高维空间里扩散得更快（"稀释"到更多方向上）。

---

## 6. 关键总结

### 6.1 核心公式速查

| 公式 | 内容 |
|:---:|:---|
| $(3.5)$ | $g(\lambda) = \displaystyle\int_{-\infty}^{\infty} f(\xi)\,e^{-i\lambda\xi}\,\mathrm{d}\xi$（Fourier 变换） |
| $(3.6)$ | $f(x) = \dfrac{1}{2\pi}\displaystyle\int_{-\infty}^{\infty} g(\lambda)\,e^{i\lambda x}\,\mathrm{d}\lambda$（Fourier 逆变换） |
| 性质 4 | $\mathcal{F}[u_{xx}] = -\lambda^2 \mathcal{F}[u]$ |
| 性质 2 | $\mathcal{F}[f_1 * f_2] = \mathcal{F}[f_1]\cdot\mathcal{F}[f_2]$ |
| $(3.22)$ | $u(x,t) = \dfrac{1}{2a\sqrt{\pi t}}\displaystyle\int_{-\infty}^{\infty}\varphi(\xi)\,e^{-(x-\xi)^2/(4a^2 t)}\,\mathrm{d}\xi$（Poisson 公式） |
| $(3.30)$ | Fourier 域解：$\widetilde{u} = \widetilde{\varphi}\,e^{-a^2\lambda^2 t} + \displaystyle\int_0^t e^{-a^2\lambda^2 (t-\tau)}\widetilde{f}(\lambda,\tau)\,\mathrm{d}\tau$ |
| $(3.29)$ | 非齐次情形：Poisson 公式 (3.22) + $\displaystyle\int_0^t$ 热源累积项 |

### 6.2 本讲逻辑链

$$
\boxed{\text{Fourier 级数}} \xrightarrow{l\to\infty} \boxed{\text{Fourier 积分公式}} \xrightarrow{\text{定义}} \boxed{\text{Fourier 变换}}
$$

$$
\boxed{\text{Fourier 变换}} \xrightarrow{\text{性质 4}} \boxed{\text{PDE} \to \text{ODE}}
\xrightarrow{\text{积分因子法}} \boxed{\widetilde{u}(\lambda, t) = \widetilde{\varphi}\,e^{-a^2\lambda^2 t} + \displaystyle\int_0^t e^{-a^2\lambda^2 (t-\tau)}\widetilde{f}\,\mathrm{d}\tau}
\xrightarrow{\text{逆变换}} \boxed{u(x,t) = \text{Poisson 公式 (3.29)}}
$$

### 6.3 与第04讲（分离变量法）的对比

| | 分离变量法 | Fourier 变换法 |
|:---:|:---|:---|
| 适用区域 | 有限区间（或有界区域） | 全空间 $\mathbb{R}$（或 $\mathbb{R}^n$） |
| 核心思想 | 把 PDE 化为 ODE + Sturm-Liouville 展开 | 把 PDE 化为 ODE + Fourier 变换/逆变换 |
| 谱结构 | 离散谱 $\lambda_n = (n\pi/l)^2$ | 连续谱 $\lambda\in\mathbb{R}$ |
| 解的形式 | 级数 $\sum c_n e^{-a^2\lambda_n t}\sin(n\pi x/l)$ | 积分 $\int \varphi(\xi)\,G(x-\xi,t)\,\mathrm{d}\xi$ |

> **深层联系**：离散谱 $\lambda_n$ 在 $l\to\infty$ 时"加密"成连续谱 $\lambda\in\mathbb{R}$，Fourier 级数变成 Fourier 积分，分离变量法的级数解变成 Fourier 变换的积分解。这是**有限维线性代数 → 连续谱算子谱理论**的统一视角。

---

## 7. 常见误区与易错点

> [!warning] 误区 1：忘记 Poisson 公式中的归一化系数
>
> 教材中 $G(x-\xi, t) = \dfrac{1}{2a\sqrt{\pi t}}\,e^{-(x-\xi)^2/(4a^2 t)}$ 的系数 $\dfrac{1}{2a\sqrt{\pi t}}$ 是从 Gauss 积分 $\displaystyle\int_{-\infty}^{\infty} e^{-a^2 t \mu^2}\,\mathrm{d}\mu = \dfrac{\sqrt{\pi}}{a\sqrt{t}}$ 中得出的。**任何遗漏这个系数的写法都是错的**——因为它决定了 $u$ 在 $t \to 0^+$ 时趋于 $\varphi$ 的归一化性质。

> [!warning] 误区 2：误以为热传导有有限传播速度
>
> 从 Poisson 公式 (3.22) 可见，**任意远处** $\xi$ 处的初始温度 $\varphi(\xi)$ 都会对 $u(x, t)$ 有贡献（只是被指数因子压低）。所以热传导的"影响范围"是全空间，**没有有限的依赖区域**。这一点与波动方程截然不同。

> [!warning] 误区 3：忘记高斯积分 $\int_{-\infty}^{\infty} e^{-\zeta^2}\,\mathrm{d}\zeta = \sqrt{\pi}$
>
> 这是整个推导中最常用到的工具。务必熟记。

> [!warning] 误区 4：性质 4 求导公式中遗漏 $i$
>
> $\mathcal{F}[u_{xx}] = -\lambda^2 \mathcal{F}[u]$（**两次求导**，出现 $-1$）；$\mathcal{F}[u_x] = i\lambda\mathcal{F}[u]$（**一次求导**，出现 $i$）。常见错误是写成 $\mathcal{F}[u_{xx}] = \lambda^2 \mathcal{F}[u]$（错号）或 $\mathcal{F}[u_x] = \lambda\mathcal{F}[u]$（漏 $i$）。

> [!warning] 误区 5：Poisson 公式的求和区间
>
> 是 $(-\infty, \infty)$，不是 $[x-at, x+at]$（那是波动方程）。任何把求和区间写成有限的都是错的。

> [!warning] 误区 6：忽略积分因子 $e^{a^2\lambda^2 t}$
>
> 直接 Fourier 变换法解非齐次方程的关键一步是 ODE 的求解。用积分因子 $e^{a^2\lambda^2 t}$ 才能处理非齐次项 $f$——这是处理**非齐次线性 ODE** 的标准武器，不能漏。波动方程的非齐次解常用**齐次化原理（Duhamel 原理）**导出，但热方程在 Fourier 域上**无需引入**齐次化原理，ODE 的积分因子已经"内置"了同样的思想。
>
> 对比：第一讲波动方程（关于 $t$ 是二阶线性）的 Cauchy 问题也可用 Fourier 变换求解，但得到的是**二阶 ODE**，需要先解齐次 ODE 得通解再求特解，过程更繁琐。这是抛物型与双曲型方程在 Fourier 域的差别。

---

## 8. 延伸思考

1. **Fourier 变换的复数形式 vs 三角形式**：本讲全部用复数形式 $e^{i\lambda x}$。如果用三角形式 $\cos\lambda x, \sin\lambda x$，会得到实对称的 Fourier 变换对。两种形式完全等价，复数形式更便于计算。

2. **$n$ 维 Poisson 公式**：见 §5 的 (3.22')。可以验证 $n$ 维热核 $G_n(\boldsymbol{x}, t) = \dfrac{1}{(4\pi a^2 t)^{n/2}}\,e^{-|\boldsymbol{x}|^2/(4a^2 t)}$ 仍然满足 $\partial_t G_n = a^2 \Delta G_n$ 和归一性 $\displaystyle\int_{\mathbb{R}^n} G_n\,\mathrm{d}\boldsymbol{x} = 1$。

3. **Poisson 公式与第09讲分离变量法的极限关系**：把分离变量法的级数解 $\sum c_n e^{-a^2\lambda_n t}\sin(n\pi x/l)$ 在 $l\to\infty$ 时取极限，应能重新得到 Poisson 公式的积分形式。这一极限过程在数学上是严格的（可由 Riemann 和 → 黎曼积分的极限来论证），但计算上比较繁琐。

4. **与概率论的联系**：Poisson 核 $K(x-\xi, t) = \dfrac{1}{2a\sqrt{\pi t}}\,e^{-(x-\xi)^2/(4a^2 t)}$ 恰好是**布朗运动**（Brownian motion）的转移概率密度（参数 $a^2$ 对应扩散系数的一半）。这个深刻的联系是 Feynman-Kac 公式的基础，把 PDE 与随机过程联系在一起，是现代数学物理的重要桥梁。

5. **二维/三维热核的"尾巴"衰减**：一维热核 $G_1(x, t) \sim t^{-1/2}$；$n$ 维热核 $G_n \sim t^{-n/2}$。所以维数越高，热核衰减越快——直观上是因为热量被"稀释"到更多方向上。

---

## 附录 A：Fourier 变换的速查表

| $f(x)$ | $\mathcal{F}[f](\lambda)$ | 备注 |
|:---:|:---:|:---|
| $1$（不存在） | $2\pi\delta(\lambda)$ | 需要分布意义 |
| $\delta(x)$ | $1$ |  |
| $e^{-\alpha x^2}$ ($\alpha > 0$) | $\sqrt{\pi/\alpha}\,e^{-\lambda^2/(4\alpha)}$ | Gauss 函数的自对偶性 |
| $e^{-\alpha|x|}$ ($\alpha > 0$) | $\dfrac{2\alpha}{\alpha^2 + \lambda^2}$ | 柯西型分布 |
| $\chi_{[-1,1]}(x)$ | $\dfrac{2\sin\lambda}{\lambda}$ | 矩形函数的 sinc 变换 |
| $f(ax)$ | $\dfrac{1}{|a|}g(\lambda/a)$ | 缩放性质 |

## 附录 B：常见 Gauss 积分

$$
\int_{-\infty}^{\infty} e^{-x^2}\,\mathrm{d}x = \sqrt{\pi},
\qquad
\int_{-\infty}^{\infty} e^{-\alpha x^2 + \beta x}\,\mathrm{d}x = \sqrt{\frac{\pi}{\alpha}}\,\exp\!\left(\frac{\beta^2}{4\alpha}\right),\quad \alpha > 0.
$$

第二式即**复指数加权 Gauss 积分**，是推导 Poisson 公式时的关键工具。

---

## 习题选讲（参考 §3 末习题）

**教材 p.62 习题 4**：证明 (3.29) 表示的函数满足非齐次方程 (3.15) 以及初始条件 (3.16)。

> **提示**：
> - 第一项的验证已在 §3 中完成；
> - 第二项的初始条件 $u(x, 0) = 0$ 是显然的（积分区间 $[0, 0]$）；
> - 第二项对方程的验证：在积分号下求导，利用 $f$ 在 $\tau = t$ 处的值（注意 $1/\sqrt{t-\tau}$ 在 $\tau\to t$ 时的可积性，对 $u_t$ 的贡献恰好是 $f(x,t)$）。

**教材 p.62 习题 6**：证明函数
$$
v(x, y, t; \xi, \eta, \tau) = \frac{1}{4\pi a^2(t-\tau)}\,\exp\!\left(-\frac{(x-\xi)^2 + (y-\eta)^2}{4a^2(t-\tau)}\right)
$$
关于 $(x,y,t)$ 满足热方程 $\partial_t v = a^2(\partial_x^2 + \partial_y^2) v$，关于 $(\xi,\eta,\tau)$ 满足**反向**热方程 $\partial_\tau v + a^2(\partial_\xi^2 + \partial_\eta^2) v = 0$。

> **提示**：直接代入计算；第二个性质涉及 $(t-\tau)$ 的反转。
