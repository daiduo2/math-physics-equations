# 补充：波动方程 Fourier 解法的完整推导与衰减分析

> [!motivation] 从公式到分析
> 已有的补充文档给出了 Fourier 变换法求解非齐次波动方程的**框架**，但几个关键问题尚未深入展开：
> 1. 从 Fourier 变换到 ODE 解的推导能否更详细？
> 2. 外力项 $f(x,t)$ 的加入是否改变解的衰减行为？
> 3. 衰减估计对初始数据和外力项分别提出什么**正则性要求**？
>
> 本节将给出 Fourier 方法的**完整推导**（不跳步），并系统分析解的**长时间渐近行为**。

---

## 1. 预备知识：Fourier 变换的基本性质

### 1.1 定义与约定

对函数 $g(x)$，$x \in \mathbb{R}^n$，定义其 Fourier 变换为：

$$
\hat{g}(\xi) = \mathcal{F}[g](\xi) = \int_{\mathbb{R}^n} g(x) e^{-i\xi \cdot x}\, dx
\tag{1.1}
$$

逆变换：

$$
g(x) = \mathcal{F}^{-1}[\hat{g}](x) = \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} \hat{g}(\xi) e^{i\xi \cdot x}\, d\xi
\tag{1.2}
$$

> [!note] 约定说明
> 不同教材对 Fourier 变换的归一化常数有不同约定（有的在正变换也带 $1/(2\pi)^{n/2}$）。本节采用**分析学常用约定**（正变换无系数，逆变换带 $1/(2\pi)^n$），与 Evans PDE 一致。

### 1.2 关键性质

**性质 1：微分变乘法**

$$
\widehat{\partial_{x_j} g}(\xi) = i\xi_j \hat{g}(\xi), \quad \widehat{\Delta g}(\xi) = -|\xi|^2 \hat{g}(\xi)
\tag{1.3}
$$

*证明*：分部积分（假设 $g$ 在无穷远处足够好）：

$$
\int_{\mathbb{R}^n} (\partial_{x_j} g) e^{-i\xi \cdot x} dx = -\int_{\mathbb{R}^n} g \cdot \partial_{x_j}(e^{-i\xi \cdot x}) dx = i\xi_j \int_{\mathbb{R}^n} g e^{-i\xi \cdot x} dx = i\xi_j \hat{g}(\xi)
$$

对 $x_j$ 再求一次导得 $-\xi_j^2 \hat{g}$，求和得 $-\sum_j \xi_j^2 \hat{g} = -|\xi|^2 \hat{g}$。

**性质 2：平移变调制**

$$
\widehat{g(x-x_0)}(\xi) = e^{-i\xi \cdot x_0} \hat{g}(\xi)
\tag{1.4}
$$

**性质 3：卷积变乘积**

$$
\widehat{g * h}(\xi) = \hat{g}(\xi) \hat{h}(\xi)
\tag{1.5}
$$

**性质 4：Plancherel 等式**

$$
\int_{\mathbb{R}^n} |g(x)|^2 dx = \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} |\hat{g}(\xi)|^2 d\xi
\tag{1.6}
$$

### 1.3 Schwartz 空间与速降函数

函数 $g \in \mathcal{S}(\mathbb{R}^n)$（Schwartz 空间）若对任意多重指标 $\alpha, \beta$：

$$
\sup_{x \in \mathbb{R}^n} |x^\alpha \partial^\beta g(x)| < \infty
$$

**关键事实**：
- $\mathcal{S}(\mathbb{R}^n)$ 在 Fourier 变换下封闭：$g \in \mathcal{S} \Rightarrow \hat{g} \in \mathcal{S}$
- 紧支集光滑函数 $C_c^\infty \subset \mathcal{S}$
- 速降函数的 Fourier 变换仍是速降的

这些事实保证了 Fourier 变换方法的合法性。

---

## 2. 齐次波动方程的 Fourier 解法（完整推导）

### 2.1 问题设定

$n$ 维齐次波动方程 Cauchy 问题：

$$
\begin{cases}
u_{tt} - a^2 \Delta \nu = 0, & x \in \mathbb{R}^n,\; t > 0 \\[6pt]
u|_{t=0} = \varphi(x), \quad \nu_t|_{t=0} = \psi(x)
\end{cases}
\tag{2.1}
$$

### 2.2 第一步：对方程做 Fourier 变换

对 (2.1) 的两边和初始条件关于空间变量 $x$ 做 Fourier 变换（视 $t$ 为参数）。

**左边**：由线性性和 (1.3)：

$$
\widehat{\nu_{tt}} = \partial_{tt} \hat{\nu}, \quad \widehat{a^2 \Delta \nu} = a^2 (-|\xi|^2) \hat{\nu} = -a^2|\xi|^2 \hat{\nu}
$$

注意 $\partial_{tt}$ 与 Fourier 变换可交换（因为 $\partial_t$ 不涉及 $x$）。

**右边**：$0$ 的 Fourier 变换是 $0$。

**初始条件**：

$$
\widehat{\nu|_{t=0}} = \hat{\varphi}(\xi), \quad \widehat{\nu_t|_{t=0}} = \hat{\psi}(\xi)
$$

综上，(2.1) 变换为：

$$
\begin{cases}
\partial_{tt} \hat{\nu}(\xi, t) + a^2|\xi|^2 \hat{\nu}(\xi, t) = 0 \\[4pt]
\hat{\nu}(\xi, 0) = \hat{\varphi}(\xi), \quad \partial_t \hat{\nu}(\xi, 0) = \hat{\psi}(\xi)
\end{cases}
\tag{2.2}
$$

### 2.3 第二步：求解参数化的 ODE

对于**每个固定的 $\xi \in \mathbb{R}^n$**，(2.2) 是关于 $t$ 的**二阶线性齐次常微分方程**：

$$
\frac{d^2 \hat{\nu}}{dt^2} + \omega_\xi^2 \hat{\nu} = 0, \quad \omega_\xi := a|\xi|
\tag{2.3}
$$

这是标准的简谐振动方程。其**特征方程**为：

$$
r^2 + \omega_\xi^2 = 0 \quad \Rightarrow \quad r = \pm i\omega_\xi
$$

**通解**（复数形式）：

$$
\hat{\nu}(\xi, t) = C_1(\xi) e^{i\omega_\xi t} + C_2(\xi) e^{-i\omega_\xi t}
\tag{2.4}
$$

**实数形式**（更常用）：

$$
\hat{\nu}(\xi, t) = A(\xi) \cos(\omega_\xi t) + B(\xi) \sin(\omega_\xi t)
\tag{2.5}
$$

### 2.4 第三步：由初始条件确定系数

对 (2.5) 关于 $t$ 求导：

$$
\partial_t \hat{\nu}(\xi, t) = -A(\xi) \omega_\xi \sin(\omega_\xi t) + B(\xi) \omega_\xi \cos(\omega_\xi t)
\tag{2.6}
$$

令 $t = 0$：

$$
\hat{\nu}(\xi, 0) = A(\xi) = \hat{\varphi}(\xi)
$$

$$
\partial_t \hat{\nu}(\xi, 0) = B(\xi) \omega_\xi = \hat{\psi}(\xi) \quad \Rightarrow \quad B(\xi) = \frac{\hat{\psi}(\xi)}{\omega_\xi} = \frac{\hat{\psi}(\xi)}{a|\xi|}
$$

代回 (2.5)，得到：

$$
\boxed{
\hat{\nu}(\xi, t) = \hat{\varphi}(\xi) \cos(a|\xi|t) + \frac{\hat{\psi}(\xi)}{a|\xi|} \sin(a|\xi|t)
}
\tag{2.7}
$$

### 2.5 第四步：Fourier 逆变换

对 (2.7) 做 Fourier 逆变换 (1.2)：

$$
\nu(x,t) = \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} e^{i\xi \cdot x} \left[ \hat{\varphi}(\xi) \cos(a|\xi|t) + \frac{\hat{\psi}(\xi)}{a|\xi|} \sin(a|\xi|t) \right] d\xi
\tag{2.8}
$$

这就是齐次波动方程解的 **Fourier 积分表示**。

### 2.6 第五步：写成卷积形式（可选但有用）

利用卷积定理 (1.5)，可将 (2.8) 写成卷积形式。定义：

$$
W_t(x) = \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} \frac{\sin(a|\xi|t)}{a|\xi|} e^{i\xi \cdot x} d\xi
\tag{2.9}
$$

这是波动方程的 **基本解**（fundamental solution）。则：

$$
\nu(x,t) = \partial_t (W_t * \varphi)(x) + (W_t * \psi)(x)
\tag{2.10}
$$

其中 $*$ 表示空间卷积：$(f * g)(x) = \int_{\mathbb{R}^n} f(x-y) g(y) dy$。

> [!note] 验证
> 由卷积定理：$\widehat{W_t * \varphi} = \hat{W}_t \cdot \hat{\varphi} = \dfrac{\sin(a|\xi|t)}{a|\xi|} \hat{\varphi}(\xi)$
>
> 而 $\widehat{\partial_t(W_t * \varphi)} = \partial_t \hat{W}_t \cdot \hat{\varphi} = \cos(a|\xi|t) \hat{\varphi}(\xi)$
>
> 两者相加正是 (2.7)。

---

## 3. 非齐次波动方程的 Fourier 解法（完整推导）

### 3.1 问题设定

$n$ 维非齐次波动方程：

$$
\begin{cases}
u_{tt} - a^2 \Delta \nu = f(x,t), & x \in \mathbb{R}^n,\; t > 0 \\[6pt]
u|_{t=0} = \varphi(x), \quad \nu_t|_{t=0} = \psi(x)
\end{cases}
\tag{3.1}
$$

由线性叠加原理，解可分解为：

$$
\nu = \nu_h + \nu_p
\tag{3.2}
$$

其中：
- $\nu_h$：齐次方程的解（初值 $\varphi, \psi$，无外力），即 §2 的结果
- $\nu_p$：非齐次方程的特解（零初值，有外力 $f$）

### 3.2 外力项的 Fourier 变换

对 (3.1) 两边做 Fourier 变换：

$$
\partial_{tt} \hat{\nu}(\xi, t) + a^2|\xi|^2 \hat{\nu}(\xi, t) = \hat{f}(\xi, t)
\tag{3.3}
$$

其中 $\hat{f}(\xi, t) = \int_{\mathbb{R}^n} f(x,t) e^{-i\xi \cdot x} dx$ 是外力项的（关于空间的）Fourier 变换。

对每个固定的 $\xi$，这是**二阶线性非齐次 ODE**：

$$
\frac{d^2 \hat{\nu}}{dt^2} + \omega_\xi^2 \hat{\nu} = \hat{f}(\xi, t), \quad \omega_\xi = a|\xi|
\tag{3.4}
$$

### 3.3 用常数变易法求解非齐次 ODE

**步骤 1：齐次解**

由 §2.3，齐次方程的通解为：

$$
\hat{\nu}_h(\xi, t) = C_1(\xi) \cos(\omega_\xi t) + C_2(\xi) \sin(\omega_\xi t)
\tag{3.5}
$$

**步骤 2：常数变易法**

设特解形式为：

$$
\hat{\nu}_p(\xi, t) = A(\xi, t) \cos(\omega_\xi t) + B(\xi, t) \sin(\omega_\xi t)
\tag{3.6}
$$

其中 $A, B$ 是待定函数。为了确定 $A, B$，增加一个约束条件：

$$
\partial_t A \cdot \cos(\omega_\xi t) + \partial_t B \cdot \sin(\omega_\xi t) = 0
\tag{3.7}
$$

对 (3.6) 求导：

$$
\partial_t \hat{\nu}_p = A \cdot (-\omega_\xi \sin(\omega_\xi t)) + B \cdot (\omega_\xi \cos(\omega_\xi t))
\tag{3.8}
$$

（利用了约束 (3.7)，$\partial_t A$ 和 $\partial_t B$ 的项被消去。）

再求一次导：

$$
\partial_{tt} \hat{\nu}_p = \partial_t A \cdot (-\omega_\xi \sin(\omega_\xi t)) + \partial_t B \cdot (\omega_\xi \cos(\omega_\xi t)) - \omega_\xi^2 (A \cos(\omega_\xi t) + B \sin(\omega_\xi t))
\tag{3.9}
$$

代入方程 (3.4)：

$$
\partial_{tt} \hat{\nu}_p + \omega_\xi^2 \hat{\nu}_p = \partial_t A \cdot (-\omega_\xi \sin(\omega_\xi t)) + \partial_t B \cdot (\omega_\xi \cos(\omega_\xi t)) = \hat{f}(\xi, t)
\tag{3.10}
$$

**步骤 3：解 $A, B$ 的方程组**

由 (3.7) 和 (3.10)，得到关于 $\partial_t A$ 和 $\partial_t B$ 的线性方程组：

$$
\begin{cases}
\partial_t A \cdot \cos(\omega_\xi t) + \partial_t B \cdot \sin(\omega_\xi t) = 0 \\[4pt]
-\partial_t A \cdot \omega_\xi \sin(\omega_\xi t) + \partial_t B \cdot \omega_\xi \cos(\omega_\xi t) = \hat{f}(\xi, t)
\end{cases}
\tag{3.11}
$$

写成矩阵形式：

$$
\begin{pmatrix} \cos(\omega_\xi t) & \sin(\omega_\xi t) \\ -\omega_\xi \sin(\omega_\xi t) & \omega_\xi \cos(\omega_\xi t) \end{pmatrix} \begin{pmatrix} \partial_t A \\ \partial_t B \end{pmatrix} = \begin{pmatrix} 0 \\ \hat{f} \end{pmatrix}
$$

系数矩阵的行列式：

$$
\cos(\omega_\xi t) \cdot \omega_\xi \cos(\omega_\xi t) - \sin(\omega_\xi t) \cdot (-\omega_\xi \sin(\omega_\xi t)) = \omega_\xi (\cos^2 + \sin^2) = \omega_\xi
$$

由 Cramer 法则：

$$
\partial_t A = \frac{1}{\omega_\xi} \det\begin{pmatrix} 0 & \sin(\omega_\xi t) \\ \hat{f} & \omega_\xi \cos(\omega_\xi t) \end{pmatrix} = -\frac{\hat{f}(\xi, t) \sin(\omega_\xi t)}{\omega_\xi}
$$

$$
\partial_t B = \frac{1}{\omega_\xi} \det\begin{pmatrix} \cos(\omega_\xi t) & 0 \\ -\omega_\xi \sin(\omega_\xi t) & \hat{f} \end{pmatrix} = \frac{\hat{f}(\xi, t) \cos(\omega_\xi t)}{\omega_\xi}
$$

积分（注意零初始条件 $A(\xi, 0) = B(\xi, 0) = 0$）：

$$
A(\xi, t) = -\int_0^t \frac{\hat{f}(\xi, \tau) \sin(\omega_\xi \tau)}{\omega_\xi} d\tau
\tag{3.12}
$$

$$
B(\xi, t) = \int_0^t \frac{\hat{f}(\xi, \tau) \cos(\omega_\xi \tau)}{\omega_\xi} d\tau
\tag{3.13}
$$

**步骤 4：化简特解**

将 (3.12)-(3.13) 代入 (3.6)：

$$
\hat{\nu}_p(\xi, t) = \cos(\omega_\xi t) \left(-\int_0^t \frac{\hat{f}(\xi, \tau) \sin(\omega_\xi \tau)}{\omega_\xi} d\tau\right) + \sin(\omega_\xi t) \left(\int_0^t \frac{\hat{f}(\xi, \tau) \cos(\omega_\xi \tau)}{\omega_\xi} d\tau\right)
$$

整理：

$$
\hat{\nu}_p(\xi, t) = \frac{1}{\omega_\xi} \int_0^t \hat{f}(\xi, \tau) \left[ \sin(\omega_\xi t) \cos(\omega_\xi \tau) - \cos(\omega_\xi t) \sin(\omega_\xi \tau) \right] d\tau
$$

利用三角恒等式 $\sin(A-B) = \sin A \cos B - \cos A \sin B$：

$$
\boxed{
\hat{\nu}_p(\xi, t) = \frac{1}{\omega_\xi} \int_0^t \hat{f}(\xi, \tau) \sin(\omega_\xi (t-\tau))\, d\tau
}
\tag{3.14}
$$

### 3.4 通解的完整表达式

综合齐次解 (2.7) 和特解 (3.14)：

$$
\boxed{
\hat{\nu}(\xi, t) = \hat{\varphi}(\xi) \cos(\omega_\xi t) + \frac{\hat{\psi}(\xi)}{\omega_\xi} \sin(\omega_\xi t) + \int_0^t \frac{\hat{f}(\xi, \tau)}{\omega_\xi} \sin(\omega_\xi(t-\tau))\, d\tau
}
\tag{3.15}
$$

其中 $\omega_\xi = a|\xi|$。

做 Fourier 逆变换，得到原问题的解：

$$
\nu(x,t) = \nu^{(h)}(x,t) + \nu^{(p)}(x,t)
\tag{3.16}
$$

其中齐次部分：

$$
\nu^{(h)}(x,t) = \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} e^{i\xi \cdot x} \left[ \hat{\varphi}(\xi) \cos(a|\xi|t) + \frac{\hat{\psi}(\xi)}{a|\xi|} \sin(a|\xi|t) \right] d\xi
\tag{3.17}
$$

外力部分：

$$
\nu^{(p)}(x,t) = \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} \int_0^t e^{i\xi \cdot x} \frac{\hat{f}(\xi, \tau)}{a|\xi|} \sin(a|\xi|(t-\tau))\, d\tau d\xi
\tag{3.18}
$$

### 3.5 外力项的卷积形式

类似于 (2.10)，外力部分也可写成卷积。交换积分次序（Fubini 定理）：

$$
\nu^{(p)}(x,t) = \int_0^t \left[ \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} e^{i\xi \cdot x} \frac{\sin(a|\xi|(t-\tau))}{a|\xi|} \hat{f}(\xi, \tau)\, d\xi \right] d\tau
$$

内层积分正是 $(W_{t-\tau} * f(\cdot, \tau))(x)$。因此：

$$
\boxed{
\nu^{(p)}(x,t) = \int_0^t (W_{t-\tau} * f(\cdot, \tau))(x)\, d\tau = \int_0^t \int_{\mathbb{R}^n} W_{t-\tau}(x-y) f(y,\tau)\, dy d\tau
}
\tag{3.19}
$$

这就是**推迟势**的 Fourier 版本。与教材的推迟势 (4.47) 是等价的——只是后者给出了 $W_t$ 在三维情形下的显式表达式（与 Kirchhoff 公式相关），而 Fourier 方法给出的是一般维度的积分表示。

---

## 4. 衰减分析：外力项是否影响解的衰减？

### 4.1 问题重述

第09讲补充文档（驻相法）已经证明：对于**齐次**波动方程，若初始数据 $\varphi, \psi \in C_c^\infty(\mathbb{R}^n)$，则解满足：

$$
|\nu^{(h)}(x,t)| \leq C \, t^{-\frac{n-1}{2}}, \quad t \gg 1
\tag{4.1}
$$

**核心问题**：加入外力项 $f(x,t)$ 后，解的衰减行为如何变化？

$$
|\nu(x,t)| \leq \; ?
$$

答案取决于外力 $f$ 的**时间行为**。下面分情形讨论。

### 4.2 情形一：外力具有紧支集（空间和时间）

**假设**：

$$
f \in C_c^\infty(\mathbb{R}^n \times [0, +\infty))
$$

即 $f(x,t)$ 在空间和**时间**上都具有紧支集。具体地，存在 $\rho > 0$ 和 $T > 0$ 使得：
- $f(x,t) = 0$ 当 $|x| > \rho$
- $f(x,t) = 0$ 当 $t > T$

**分析**：

由 (3.18) 或 (3.19)，外力贡献为：

$$
\nu^{(p)}(x,t) = \int_0^T (W_{t-\tau} * f(\cdot, \tau))(x)\, d\tau
$$

对每个固定的 $\tau \in [0, T]$，$W_{t-\tau} * f(\cdot, \tau)$ 是齐次波动方程在时刻 $t-\tau$ 的解（初值为零，初速度为 $f(\cdot, \tau)$）。由 (4.1)：

$$
|(W_{t-\tau} * f(\cdot, \tau))(x)| \leq C_f \, (t-\tau)^{-\frac{n-1}{2}}, \quad t-\tau \gg 1
$$

由于 $\tau \in [0, T]$，当 $t > T + 1$ 时，$t-\tau \geq t-T \geq 1$，且 $t-\tau \sim t$（因为 $T$ 固定）。因此：

$$
|\nu^{(p)}(x,t)| \leq \int_0^T C_f (t-\tau)^{-\frac{n-1}{2}} d\tau \leq T \cdot C_f (t-T)^{-\frac{n-1}{2}} \leq C' t^{-\frac{n-1}{2}}
\tag{4.2}
$$

**结论**：

$$
\boxed{
\text{若 } f \text{ 时空紧支集，则 } |\nu(x,t)| \leq C t^{-\frac{n-1}{2}} \text{（衰减率与齐次情形相同）}
}
\tag{4.3}
$$

**物理意义**：外力只在有限时间内施加。外力"关掉"后，系统自由演化，其长时间行为由齐次方程主导。

### 4.3 情形二：外力随时间衰减

**假设**：

$$
f(x,t) = g(x) \cdot h(t), \quad g \in C_c^\infty(\mathbb{R}^n), \quad |h(t)| \leq C(1+t)^{-\alpha}, \; \alpha > 0
$$

**分析**：

外力贡献：

$$
\nu^{(p)}(x,t) = \int_0^t h(\tau) \cdot (W_{t-\tau} * g)(x)\, d\tau
$$

当 $t-\tau \gg 1$ 时，$|(W_{t-\tau} * g)(x)| \leq C (t-\tau)^{-\frac{n-1}{2}}$。

将积分分为两部分：

$$
\int_0^{t/2} + \int_{t/2}^t
$$

**第一部分** $\int_0^{t/2}$：$t-\tau \geq t/2$，故 $(t-\tau)^{-\frac{n-1}{2}} \leq C t^{-\frac{n-1}{2}}$。积分区间长度 $t/2$，被积函数还需乘以 $h(\tau)$：

$$
\left|\int_0^{t/2}\right| \leq C t^{-\frac{n-1}{2}} \int_0^{t/2} |h(\tau)| d\tau
$$

- 若 $\alpha > 1$（$h$ 可积）：$\int_0^{t/2} |h| \leq \int_0^\infty |h| < \infty$，故第一部分 $\leq C t^{-\frac{n-1}{2}}$
- 若 $0 < \alpha \leq 1$：$\int_0^{t/2} |h| \leq C t^{1-\alpha}$（当 $\alpha \neq 1$）或 $C \ln t$（当 $\alpha = 1$）

**第二部分** $\int_{t/2}^t$：$\tau \geq t/2$，故 $|h(\tau)| \leq C t^{-\alpha}$。区间长度 $t/2$，而 $(W_{t-\tau} * g)$ 的 $L^\infty$ 范数有界（由能量估计）：

$$
\left|\int_{t/2}^t\right| \leq C t^{-\alpha} \cdot \int_{t/2}^t 1 \cdot d\tau \leq C t^{1-\alpha}
$$

综合：

| $\alpha$ 的范围 | 外力贡献的主导衰减率 |
|:---:|:---:|
| $\alpha > \dfrac{n+1}{2}$ | $t^{-\frac{n-1}{2}}$（齐次主导） |
| $\dfrac{n-1}{2} < \alpha \leq \dfrac{n+1}{2}$ | $t^{-\frac{n-1}{2}}$ 或更慢 |
| $1 < \alpha \leq \dfrac{n-1}{2}$ | $t^{1-\alpha}$（外力主导） |
| $\alpha = 1$ | $t^{-\frac{n-1}{2}} \ln t$ 或 $t^0 \ln t$ |
| $0 < \alpha < 1$ | $t^{1-\alpha}$（外力主导，不衰减到0） |

**关键结论**：

$$
\boxed{
\text{外力衰减得足够快 } (\alpha > 1) \text{ 时，解仍衰减；若外力衰减太慢 } (\alpha \leq 1) \text{，外力贡献可能主导长时间行为}
}
\tag{4.4}
$$

### 4.4 情形三：外力不随时间衰减（持续外力）

**假设**：$f(x,t) = g(x)$（不依赖于 $t$，持续施加）。

**分析**：

此时 $h(t) = 1$，$\alpha = 0$。由上述分析，第二部分：

$$
\int_{t/2}^t (W_{t-\tau} * g)(x) d\tau
$$

令 $s = t-\tau$，则 $ds = -d\tau$，积分变为：

$$
\int_0^{t/2} (W_s * g)(x) ds
$$

当 $s \gg 1$ 时，$|(W_s * g)(x)| \leq C s^{-\frac{n-1}{2}}$。若 $n \geq 3$，$s^{-\frac{n-1}{2}}$ 在 $[1, \infty)$ 上可积，故积分收敛到有限极限（当 $t \to \infty$）。

若 $n = 1, 2$，积分发散或增长。

**更精细的分析**：持续外力下，系统可能达到一个**稳态振荡**或**共振增长**。这超出了简单的衰减估计框架，需要分析外力频率与系统本征频率的关系。

> [!warning] 持续外力的复杂性
> 若外力是周期性的（如 $f(x,t) = g(x) e^{i\omega t}$），可能发生**共振**：当外力频率 $\omega$ 与系统的某本征频率 $a|\xi|$ 匹配时，解可能随时间线性增长（而非衰减）。
>
> 这是 Fourier 方法的优势所在：在频域中，共振对应于分母 $\omega_\xi^2 - \omega^2$ 的零点，分析变得透明。

---

## 5. 正则性与光滑性要求

### 5.1 解的存在性与正则性

Fourier 方法不仅给出解的公式，还自然揭示了正则性要求。

**定理 5.1**（Fourier 解的正则性）：设 $s \in \mathbb{R}$，考虑 Sobolev 空间 $H^s(\mathbb{R}^n)$。

**(a) 齐次方程**：若 $(\varphi, \psi) \in H^{s+1}(\mathbb{R}^n) \times H^s(\mathbb{R}^n)$，则

$$
\nu \in C([0,\infty); H^{s+1}(\mathbb{R}^n)) \cap C^1([0,\infty); H^s(\mathbb{R}^n))
$$

**(b) 非齐次方程**：若 additionally $f \in L^1_{loc}([0,\infty); H^s(\mathbb{R}^n))$，则上述正则性仍然成立。

*证明思路*：在 Fourier 空间中，$H^s$ 范数等价于 $\int (1+|\xi|^2)^s |\hat{g}(\xi)|^2 d\xi$。解 (3.15) 中的因子 $\cos(a|\xi|t)$ 和 $\sin(a|\xi|t)/(a|\xi|)$ 都是有界的（后者在 $\xi=0$ 处需要 $|\xi|^{-1}$ 被 $H^s$ 权重控制，要求 $s \geq 0$ 或适当处理低频频 singularity）。

### 5.2 逐点衰减所需的正则性

第09讲补充文档（驻相法）要求初始数据 $C_c^\infty$（光滑紧支集）。这可以放宽：

**定理 5.2**（衰减的正则性门槛）：

设 $n \geq 2$。若 $(\varphi, \psi) \in C_c^{[(n+1)/2]+1}(\mathbb{R}^n) \times C_c^{[(n+1)/2]}(\mathbb{R}^n)$（即 $\varphi$ 有 $[(n+1)/2]+1$ 阶连续导数，$\psi$ 有 $[(n+1)/2]$ 阶，且都紧支集），则齐次解满足：

$$
|\nu^{(h)}(x,t)| \leq C (1+t)^{-\frac{n-1}{2}}
\tag{5.1}
$$

**为什么是这些导数？**

驻相法估计需要对被积函数求导。公式 (2.8) 中的振幅涉及 $\hat{\varphi}$ 和 $\hat{\psi}/|\xi|$。由 Fourier 变换的性质：

$$
\widehat{\partial^\alpha \varphi}(\xi) = (i\xi)^\alpha \hat{\varphi}(\xi)
$$

$\varphi \in C_c^m$ 意味着 $|\hat{\varphi}(\xi)| \leq C(1+|\xi|)^{-m}$（速降的阶数与光滑性相关）。为了让径向积分收敛并应用驻相法，需要 $m$ 足够大。

具体地，(2.8) 中的被积函数需要关于 $\xi$ 有大约 $(n+1)/2$ 阶的可控导数，这对应于 $\varphi$ 有约 $(n+1)/2$ 阶光滑性。

| 维度 $n$ | $\varphi$ 所需光滑性 | $\psi$ 所需光滑性 | 备注 |
|:---:|:---:|:---:|:---|
| 2 | $C_c^2$ | $C_c^1$ | 2D 衰减 $t^{-1/2}$ |
| 3 | $C_c^3$ | $C_c^2$ | 3D 衰减 $t^{-1}$ |
| 4 | $C_c^3$ | $C_c^2$ | 4D 衰减 $t^{-3/2}$ |
| $n$ | $C_c^{[\frac{n+1}{2}]+1}$ | $C_c^{[\frac{n+1}{2}]}$ | 一般公式 |

### 5.3 外力项的正则性要求

对于外力贡献 $\nu^{(p)}$，衰减分析 (§4) 假设了 $f$ 的时空紧支集。更一般地：

**定理 5.3**（外力贡献的衰减正则性）：

设 $n \geq 2$，$f \in C_c^m(\mathbb{R}^n \times [0,\infty))$（时空紧支集，$m$ 阶光滑）。则外力贡献满足：

$$
|\nu^{(p)}(x,t)| \leq C (1+t)^{-\frac{n-1}{2}}
\tag{5.2}
$$

其中 $m \geq [(n+1)/2]$。

**若外力不具紧支集**，则需要 $f(\cdot, t)$ 关于 $x$ 足够光滑且速降，且关于 $t$ 的衰减足够快（见 §4.3 的分析）。

### 5.4 正则性的"最优性"

上述正则性要求**不是最优的**（即可能存在更弱的条件仍保证衰减）。现代调和分析的工具可以得到更精细的结果：

- **Strichartz 估计**：允许 $L^p$ 型初值，给出 $L^q$ 型衰减
- **局部平滑效应**（local smoothing）：波动方程在某些函数空间中具有额外的正则性
- **Hardy 空间 / Besov 空间**：在这些更精细的空间框架下，正则性门槛可以降低

但这些工具超出了基础讨论班的范围。对于教学目的，$C_c^m$ 的光滑性假设是最清晰且充分的选择。

---

## 6. 综合总结

### 6.1 Fourier 解法的完整公式

$$
\nu(x,t) = \nu^{(h)}(x,t) + \nu^{(p)}(x,t)
$$

**齐次部分**：

$$
\nu^{(h)}(x,t) = \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} e^{i\xi \cdot x} \left[ \hat{\varphi}(\xi) \cos(a|\xi|t) + \frac{\hat{\psi}(\xi)}{a|\xi|} \sin(a|\xi|t) \right] d\xi
$$

**外力部分**：

$$
\nu^{(p)}(x,t) = \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} \int_0^t e^{i\xi \cdot x} \frac{\hat{f}(\xi, \tau)}{a|\xi|} \sin(a|\xi|(t-\tau))\, d\tau d\xi
$$

### 6.2 衰减行为总结

| 情形 | 衰减率 | 条件 |
|:---|:---:|:---|
| 齐次方程 | $t^{-\frac{n-1}{2}}$ | $\varphi, \psi \in C_c^{[(n+1)/2]+1}$ |
| 外力时空紧支集 | $t^{-\frac{n-1}{2}}$ | $f \in C_c^m$，$m \geq [(n+1)/2]$ |
| 外力 $t^{-\alpha}$ 衰减 | 见 §4.3 表格 | 取决于 $\alpha$ 与 $n$ 的关系 |
| 持续外力（不衰减） | 可能不衰减 | 需具体分析频率匹配 |

### 6.3 与已有讲义的衔接

| 已有内容 | 本节补充 |
|:---|:---|
| 第08讲§3：Kirchhoff + 紧支集得 3D 衰减 $t^{-1}$ | 本节 §4-5 给出**所有维度**的衰减分析，并明确正则性门槛 |
| 第09讲补充：驻相法得统一衰减 $t^{-(n-1)/2}$ | 本节 §4 将驻相法结果**扩展到非齐次方程**，分析外力项的影响 |
| 补充：非齐次 Cauchy 问题的 Fourier 解法 | 本节 §2-3 给出**更详细的 ODE 推导**（常数变易法完整步骤） |
| 补充：Fourier 方法与驻波法的区别 | 本节 §5 的**正则性分析**进一步揭示两种方法在"解的光滑性"上的差异 |

---

## 参考文献

1. L. C. Evans, *Partial Differential Equations*, AMS, 2010. Chapter 4（波动方程的 Fourier 分析与球平均法）
2. G. B. Folland, *Real Analysis*, Wiley, 1999. Chapter 8（Fourier 分析与振荡积分）
3. S. Klainerman, "Uniform decay estimates and the Lorentz invariance of the classical wave equation", *Comm. Pure Appl. Math.*, 1985.（衰减估计的经典文献）
4. 谷超豪等, 《数学物理方程》, 高等教育出版社.（教材第4章）
