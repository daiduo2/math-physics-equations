# 补充：非齐次波动方程 Cauchy 问题的 Fourier 解法

> [!motivation] 教材方法的回顾与追问
> 教材 §4 第 5 段用**齐次化原理**（Duhamel 原理）求解非齐次波动方程的 Cauchy 问题，核心思想是：把持续外力的作用分解为一系列"脉冲"的叠加，每个脉冲用齐次方程的 Kirchhoff 公式求解，最后对时间参数积分，得到**推迟势** (4.47)。
>
> **自然的追问**：除了齐次化原理，还有没有别的方法？特别地，第一章 §3 中使用的**分离变量法**（驻波法）能否推广到非齐次 Cauchy 问题？
>
> 答案是**肯定的**。但全空间 $\mathbb{R}^3$ 没有有界区域那样的离散特征函数，需要把 Fourier 级数（离散谱）换成 **Fourier 变换（连续谱）**。这正是本节要展开的内容。

---

## 1. 核心思想：从离散谱到连续谱

### 1.1 有界区域的驻波法（回顾）

在有界区域 $\Omega$ 上，Laplacian 算子 $-\Delta$ 带有边界条件时具有**离散特征值**：

$$
-\Delta \phi_n = \lambda_n \phi_n, \quad \lambda_1 \leq \lambda_2 \leq \cdots \to +\infty
$$

特征函数 $\{\phi_n\}$ 构成 $L^2(\Omega)$ 的完备正交基。将解展开为：

$$
u(x,t) = \sum_n T_n(t) \phi_n(x)
$$

代入方程后，时间系数满足二阶 ODE：

$$
T_n''(t) + a^2\lambda_n T_n(t) = f_n(t)
$$

### 1.2 全空间的"连续谱版本"

在全空间 $\mathbb{R}^3$ 上，Laplacian 算子 $-\Delta$ 没有离散特征值。但"平面波" $e^{ik\cdot x}$ 是广义特征函数：

$$
-\Delta e^{ik\cdot x} = |k|^2 e^{ik\cdot x}, \quad k \in \mathbb{R}^3
$$

特征值 $|k|^2$ 是**连续**的（覆盖 $[0, +\infty)$）。此时，Fourier 级数的求和 $\sum_n$ 替换为 Fourier 变换的积分 $\int_{\mathbb{R}^3} dk$。

**Fourier 变换的定义**：对函数 $u(x,t)$（视 $t$ 为参数），

$$
\hat{u}(k,t) = \int_{\mathbb{R}^3} u(x,t) e^{-ik\cdot x}\,dx
$$

$$
u(x,t) = \frac{1}{(2\pi)^3}\int_{\mathbb{R}^3} \hat{u}(k,t) e^{ik\cdot x}\,dk
$$

$e^{ik\cdot x}$ 就是全空间上的"驻波基底"，只是现在有**不可数无穷多个**（由 $k \in \mathbb{R}^3$ 参数化）。

---

## 2. Fourier 变换法解非齐次波动方程（详细推导）

### 2.1 问题设定

三维非齐次波动方程 Cauchy 问题：

$$
\begin{cases}
u_{tt} - a^2\Delta u = f(x,t), & x \in \mathbb{R}^3,\; t > 0 \\[6pt]
u|_{t=0} = \varphi(x), \quad u_t|_{t=0} = \psi(x)
\end{cases}
\tag{A.1}
$$

### 2.2 第一步：对方程两边做 Fourier 变换

对空间变量 $x$ 做 Fourier 变换（视 $t$ 为参数）。利用关键性质：

$$
\widehat{\Delta u}(k,t) = -|k|^2 \hat{u}(k,t)
$$

（这是因为 $\Delta e^{ik\cdot x} = -|k|^2 e^{ik\cdot x}$，Fourier 变换把微分变为代数。）

对 (A.1) 两边做 Fourier 变换：

$$
\frac{\partial^2 \hat{u}}{\partial t^2}(k,t) + a^2|k|^2 \hat{u}(k,t) = \hat{f}(k,t)
$$

$$
\hat{u}(k,0) = \hat{\varphi}(k), \quad \frac{\partial \hat{u}}{\partial t}(k,0) = \hat{\psi}(k)
\tag{A.2}
$$

### 2.3 第二步：对每个 $k$ 求解 ODE

对于**固定的 $k$**，(A.2) 是一个关于 $t$ 的**二阶线性非齐次常微分方程**：

$$
\frac{d^2 \hat{u}}{dt^2} + \omega_k^2 \hat{u} = \hat{f}(k,t), \quad \omega_k := a|k|
$$

初始条件：$\hat{u}(k,0) = \hat{\varphi}(k)$，$\hat{u}_t(k,0) = \hat{\psi}(k)$。

这是标准的振动方程，可用常数变易法或 Green 函数法求解。齐次解为：

$$
\hat{u}_h(k,t) = A(k)\cos(\omega_k t) + B(k)\sin(\omega_k t)
$$

非齐次方程的特解（用常数变易法，或直接用积分公式）：

$$
\hat{u}_p(k,t) = \frac{1}{\omega_k}\int_0^t \hat{f}(k,\tau)\sin(\omega_k(t-\tau))\,d\tau
$$

**通解**（满足初始条件）：

$$
\boxed{\hat{u}(k,t) = \hat{\varphi}(k)\cos(\omega_k t) + \frac{\hat{\psi}(k)}{\omega_k}\sin(\omega_k t) + \frac{1}{\omega_k}\int_0^t \hat{f}(k,\tau)\sin(\omega_k(t-\tau))\,d\tau}
\tag{A.3}
$$

### 2.4 第三步：Fourier 逆变换

将 (A.3) 做 Fourier 逆变换，得到原问题的解：

$$
u(x,t) = \frac{1}{(2\pi)^3}\int_{\mathbb{R}^3}\left[\hat{\varphi}(k)\cos(a|k|t) + \frac{\hat{\psi}(k)}{a|k|}\sin(a|k|t)\right]e^{ik\cdot x}\,dk + \frac{1}{(2\pi)^3}\int_{\mathbb{R}^3}\int_0^t \frac{\hat{f}(k,\tau)}{a|k|}\sin(a|k|(t-\tau))e^{ik\cdot x}\,d\tau dk
$$

第一项对应齐次方程的解（由初值 $\varphi, \psi$ 决定），第二项对应外力的贡献。

---

## 3. 与教材齐次化原理的对比

| | **齐次化原理**（教材 §4） | **Fourier 变换法**（本节） |
|:---:|:---|:---|
| **核心思想** | 把外力分解为脉冲序列，叠加推迟势 | 把解分解为平面波，每个波满足 ODE |
| **空间操作** | 球平均 / 体积分（几何方法） | Fourier 变换（分析方法） |
| **时间操作** | 对参数 $\tau$ 积分 | 对每个频率求解 ODE |
| **适用范围** | 常系数、全空间 | 常系数、全空间（也适用周期边界） |
| **结果形式** | 推迟势（体积分）(4.47) | Fourier 积分 (A.3) |
| **优点** | 结果有明确物理意义（推迟势） | 推导系统、适用于各类线性 PDE |
| **缺点** | 推导依赖具体维度的几何技巧 | 需要计算 Fourier 变换和逆变换 |

### 3.1 两种方法的等价性

可以严格证明：Fourier 变换法得到的解与齐次化原理得到的推迟势 (4.47) 是**同一个函数**。

**直观理解**：
- 齐次化原理从**时空几何**出发（球面上的脉冲传播）
- Fourier 变换法从**频域分解**出发（不同波数的振动叠加）
- 两者是同一物理现象在不同数学框架下的描述

### 3.2 为什么教材没有讲 Fourier 变换法？

教材第一章 §4 的目标是给出一个**显式的几何公式**（Kirchhoff / Poisson / 推迟势），这在物理上直观且便于定性分析（如 §5 的依赖区域、惠更斯原理）。

Fourier 变换法虽然系统，但逆变换的积分通常难以显式计算。教材第二章 §3 才系统引入 Fourier 变换解**热方程**的 Cauchy 问题。对于波动方程，齐次化原理 + Kirchhoff 公式是更"精巧"的路径。

---

## 4. 一维情形的对照（最清晰）

### 4.1 一维非齐次波动方程

$$
\begin{cases}
u_{tt} - a^2 u_{xx} = f(x,t), & x \in \mathbb{R},\; t > 0 \\[4pt]
u|_{t=0} = \varphi(x), \quad u_t|_{t=0} = \psi(x)
\end{cases}
$$

### 4.2 Fourier 变换法

对 $x$ 做 Fourier 变换，设 $\hat{u}(k,t) = \int_{-\infty}^{+\infty} u(x,t)e^{-ikx}\,dx$：

$$
\hat{u}_{tt} + a^2k^2 \hat{u} = \hat{f}(k,t)
$$

解（$\omega = a|k|$）：

$$
\hat{u}(k,t) = \hat{\varphi}(k)\cos(\omega t) + \frac{\hat{\psi}(k)}{\omega}\sin(\omega t) + \int_0^t \frac{\hat{f}(k,\tau)}{\omega}\sin(\omega(t-\tau))\,d\tau
$$

### 4.3 与 d'Alembert 公式 + Duhamel 原理的对比

一维齐次方程的解是 d'Alembert 公式：

$$
u_h(x,t) = \frac{\varphi(x+at) + \varphi(x-at)}{2} + \frac{1}{2a}\int_{x-at}^{x+at}\psi(s)\,ds
$$

用 Duhamel 原理，非齐次方程的解为：

$$
u(x,t) = u_h(x,t) + \int_0^t w(x,t;\tau)\,d\tau
$$

其中 $w$ 满足 $w_{tt} - a^2w_{xx} = 0$，$w|_{t=\tau}=0$，$w_t|_{t=\tau} = f(x,\tau)$。

由 d'Alembert 公式：

$$
w(x,t;\tau) = \frac{1}{2a}\int_{x-a(t-\tau)}^{x+a(t-\tau)} f(s,\tau)\,ds
$$

因此：

$$
u(x,t) = u_h(x,t) + \frac{1}{2a}\int_0^t\int_{x-a(t-\tau)}^{x+a(t-\tau)} f(s,\tau)\,ds d\tau
$$

**验证等价性**：对 Fourier 解做逆变换，利用

$$
\frac{1}{2\pi}\int_{-\infty}^{+\infty} \frac{\sin(a|k|t)}{a|k|}e^{ikx}\,dk = \frac{1}{2a}\mathbf{1}_{[-at,at]}(x)
$$

（矩形函数的 Fourier 变换是 sinc 函数）即可得到相同的公式。

---

## 5. "驻波法"这个名字的澄清

### 5.1 有界区域 = 真正的驻波

在有界区域上，分离变量法得到的解是**驻波**（standing wave）：

$$
u_n(x,t) = \phi_n(x)(A_n\cos(\omega_n t) + B_n\sin(\omega_n t))
$$

每个模式 $\phi_n(x)$ 在空间中固定不动，只有振幅随时间振荡。这是"驻波"一词的来源。

### 5.2 全空间 = 行波的叠加

在全空间上，Fourier 变换分解的是**行波**（traveling wave）$e^{ik\cdot x}$，而非驻波。利用 Euler 公式：

$$
e^{ik\cdot x} = \cos(k\cdot x) + i\sin(k\cdot x)
$$

每个 Fourier 分量是向不同方向传播的平面波。解的表达式 (A.3) 中，$\cos(a|k|t)$ 和 $\sin(a|k|t)$ 可写成：

$$
\cos(a|k|t) = \frac{e^{ia|k|t} + e^{-ia|k|t}}{2}, \quad \sin(a|k|t) = \frac{e^{ia|k|t} - e^{-ia|k|t}}{2i}
$$

这对应向右传播和向左传播的波。

> [!note] 因此严格来说，全空间 Fourier 变换法分解的是**行波**而非驻波。但在数学结构上，它完全平行于有界区域的分离变量法——只是把离散求和换成了连续积分。如果把"驻波法"理解为"在频域/谱域分解后求解 ODE"的框架，那么 Fourier 变换法就是这个框架在全空间上的自然实现。

---

## 6. 总结

| 情形 | 方法 | "基底" | 求解步骤 |
|:---:|:---|:---|:---|
| **有界区域** | 分离变量法（驻波法） | 离散特征函数 $\phi_n$ | 展开 $\to$ ODE $\to$ 叠加 |
| **全空间** | Fourier 变换法 | 连续平面波 $e^{ik\cdot x}$ | 变换 $\to$ ODE $\to$ 逆变换 |
| **全空间** | 齐次化原理（教材） | 脉冲响应 | 脉冲分解 $\to$ 推迟势 $\to$ 积分 |

三种方法在数学上是等价的，但各有优势：
- **分离变量法 / Fourier 变换法**：系统性强，适用于各类线性常系数 PDE，是工程和应用数学中最常用的方法
- **齐次化原理 + Kirchhoff 公式**：几何直观强，便于物理理解和定性分析

教材第一章选择齐次化原理，是因为它的结果（推迟势）与 §5 的依赖区域、惠更斯原理等内容衔接更紧密。Fourier 变换法则在第二章热方程中成为主角。
