# 补充：Fourier 方法与驻波法的区别与联系

> [!motivation] 两种方法，一个本质
> 教材和讲义中已经分别介绍了两种求解波动方程的重要方法：
> - **Fourier 方法**（全空间）：对空间变量做 Fourier 变换，将 PDE 化为 ODE
> - **驻波法**（分离变量法，有界区域）：先求空间算子的特征函数基底，再解时间的 ODE
>
> 这两种方法看似不同——一个用积分，一个用级数；一个处理全空间，一个处理有界区域。但它们的**数学本质是完全相同的**：都是将 Laplacian 算子"对角化"，在"谱空间"中求解。
>
> 本节将系统对比这两种方法，揭示它们统一的谱分解视角。

---

## 1. 方法概述：从两个例子出发

### 1.1 Fourier 方法（全空间 Cauchy 问题）

**问题**：$n$ 维波动方程的 Cauchy 问题

$$
\begin{cases}
u_{tt} - a^2 \Delta \nu = 0, & x \in \mathbb{R}^n,\; t > 0 \\
\nu|_{t=0} = \varphi(x), \quad \nu_t|_{t=0} = \psi(x)
\end{cases}
\tag{1.1}
$$

**Fourier 方法的步骤**：

**步骤 1**：对空间变量 $x$ 做 Fourier 变换（视 $t$ 为参数）：

$$
\hat{\nu}(\xi, t) = \int_{\mathbb{R}^n} \nu(x,t) e^{-i\xi \cdot x}\, dx
\tag{1.2}
$$

**步骤 2**：利用 $\widehat{\Delta \nu} = -|\xi|^2 \hat{\nu}$，波动方程变为：

$$
\partial_{tt} \hat{\nu}(\xi, t) + a^2 |\xi|^2 \hat{\nu}(\xi, t) = 0
\tag{1.3}
$$

这是关于 $t$ 的**二阶线性常微分方程**，参数 $\xi$ 是" frozen "（固定的）。

**步骤 3**：对每个固定的 $\xi$，解这个 ODE：

$$
\hat{\nu}(\xi, t) = \hat{\varphi}(\xi) \cos(a|\xi|t) + \hat{\psi}(\xi) \frac{\sin(a|\xi|t)}{a|\xi|}
\tag{1.4}
$$

**步骤 4**：逆 Fourier 变换得到原问题的解：

$$
\nu(x,t) = \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} e^{i\xi \cdot x} \left[ \hat{\varphi}(\xi) \cos(a|\xi|t) + \hat{\psi}(\xi) \frac{\sin(a|\xi|t)}{a|\xi|} \right] d\xi
\tag{1.5}
$$

> [!note] 核心特征
> Fourier 方法中，"基底函数"是**平面波** $e^{i\xi \cdot x}$，参数 $\xi \in \mathbb{R}^n$ **连续变化**。解是这些平面波的"连续叠加"（积分）。

---

### 1.2 驻波法（有界区域分离变量）

**问题**：有界区域 $\Omega \subset \mathbb{R}^n$ 上的波动方程（以 Dirichlet 边界为例）

$$
\begin{cases}
u_{tt} - a^2 \Delta \nu = 0, & x \in \Omega,\; t > 0 \\
\nu|_{\partial\Omega} = 0 \\
\nu|_{t=0} = \varphi(x), \quad \nu_t|_{t=0} = \psi(x)
\end{cases}
\tag{1.6}
$$

**驻波法的步骤**：

**步骤 1**：先求空间算子的特征值问题（**与时间无关**）：

$$
\begin{cases}
-\Delta \phi_k = \lambda_k \phi_k, & x \in \Omega \\
\phi_k|_{\partial\Omega} = 0
\end{cases}
\tag{1.7}
$$

这是 **Helmholtz 方程**的边值问题。解得：
- 离散特征值：$0 < \lambda_1 \leq \lambda_2 \leq \lambda_3 \leq \cdots \to +\infty$
- 对应的特征函数：$\phi_1(x), \phi_2(x), \phi_3(x), \ldots$

这些特征函数构成 $L^2(\Omega)$ 的**完备正交基**，称为**驻波基底**。

**步骤 2**：将解展开为驻波基底的线性组合：

$$
\nu(x,t) = \sum_{k=1}^{\infty} T_k(t) \phi_k(x)
\tag{1.8}
$$

其中 $T_k(t)$ 是待求的时间系数。

**步骤 3**：将展开式代入波动方程。利用 $-\Delta \phi_k = \lambda_k \phi_k$：

$$
\sum_{k=1}^{\infty} \left[ T_k''(t) + a^2 \lambda_k T_k(t) \right] \phi_k(x) = 0
\tag{1.9}
$$

由于 $\{\phi_k\}$ 正交，两边同乘 $\phi_j(x)$ 并在 $\Omega$ 上积分，得：

$$
T_j''(t) + a^2 \lambda_j T_j(t) = 0, \quad j = 1, 2, 3, \ldots
\tag{1.10}
$$

这是**可数个独立的二阶线性 ODE**。

**步骤 4**：解每个 ODE。由初始条件确定系数：

$$
T_k(t) = A_k \cos(a\sqrt{\lambda_k}\, t) + B_k \sin(a\sqrt{\lambda_k}\, t)
\tag{1.11}
$$

其中 $A_k = (\varphi, \phi_k)_{L^2}$，$B_k = (\psi, \phi_k)_{L^2} / (a\sqrt{\lambda_k})$。

**步骤 5**：写出最终解：

$$
\nu(x,t) = \sum_{k=1}^{\infty} \left[ A_k \cos(a\sqrt{\lambda_k}\, t) + B_k \sin(a\sqrt{\lambda_k}\, t) \right] \phi_k(x)
\tag{1.12}
$$

> [!note] 核心特征
> 驻波法中，"基底函数"是**特征函数** $\phi_k(x)$，指标 $k \in \mathbb{N}$ **离散取值**。解是这些特征函数的"离散叠加"（级数）。

---

## 2. 本质对比：连续谱 vs 离散谱

### 2.1 统一的谱分解视角

两种方法的本质都是**谱分解**（Spectral Decomposition）。将 Laplacian 算子 $-\Delta$ 视为某个函数空间上的线性算子，找到它的"特征方向"，然后在这些方向上分别求解。

| 对比维度 | **Fourier 方法**（全空间） | **驻波法**（有界区域） |
|:---:|:---|:---|
| **定义域** | $\mathbb{R}^n$（无界） | $\Omega$（有界） |
| **边界条件** | 无（或要求 $u \to 0$ 在 $\infty$） | Dirichlet / Neumann / Robin |
| **算子 $-\Delta$ 的谱** | **连续谱**：$[0, +\infty)$ | **离散谱**：$\{\lambda_k\}_{k=1}^{\infty}$ |
| **"特征函数"** | 平面波 $e^{i\xi \cdot x}$，$\xi \in \mathbb{R}^n$ | 特征函数 $\phi_k(x)$，$k \in \mathbb{N}$ |
| **正交性** | $\int_{\mathbb{R}^n} e^{i\xi \cdot x} \overline{e^{i\eta \cdot x}} dx = (2\pi)^n \delta(\xi - \eta)$（Dirac $\delta$） | $\int_{\Omega} \phi_k(x) \phi_j(x) dx = \delta_{kj}$（Kronecker $\delta$） |
| **完备性** | Fourier 逆变换：$f(x) = \frac{1}{(2\pi)^n} \int \hat{f}(\xi) e^{i\xi \cdot x} d\xi$ | 广义 Fourier 级数：$f(x) = \sum_k (f, \phi_k) \phi_k(x)$ |
| **解的表示** | **积分**（连续叠加） | **级数**（离散叠加） |
| **时间方程** | 单参数族 ODE：$\hat{\nu}'' + a^2|\xi|^2 \hat{\nu} = 0$ | 可数个 ODE：$T_k'' + a^2\lambda_k T_k = 0$ |

> [!motivation] 关键洞见
> Fourier 变换和 Fourier 级数不是两种"不同的技巧"——它们是同一个**谱定理**在不同场景下的表现：
> - 有界区域 + 边界条件 $\Rightarrow$ 紧自伴算子 $\Rightarrow$ **离散谱**（级数）
> - 全空间 + 无边界 $\Rightarrow$ 连续谱 $\Rightarrow$ **连续谱**（积分）
>
> 数学上统一于**自伴算子的谱定理**（Spectral Theorem for Self-Adjoint Operators）。

---

### 2.2 为什么谱的类型不同？

**有界区域 $\Rightarrow$ 离散谱**

在有界区域 $\Omega$ 上，带有边界条件的 Laplacian 算子 $-\Delta$ 是**紧自伴算子**（在适当的 Sobolev 空间中）。紧算子的谱定理保证：
- 特征值是离散的
- 特征函数构成完备正交基
- 这是线性代数中"对称矩阵可对角化"的无穷维推广

**全空间 $\Rightarrow$ 连续谱**

在全空间 $\mathbb{R}^n$ 上，$-\Delta$ 不是紧算子（定义域"太大"了）。平面波 $e^{i\xi \cdot x}$ 不是 $L^2(\mathbb{R}^n)$ 中的函数（它们不可积），而是**广义特征函数**（分布意义下的特征函数）。此时谱定理给出的是**投影值测度**（Projection-Valued Measure），表现为 Fourier 变换而非 Fourier 级数。

> [!note] 物理直觉
> - 有界区域：波被边界"囚禁"，只能以离散的"共振频率"振动（如吉他弦的固定音高）
> - 全空间：波自由传播，频率连续可调（如白噪音包含所有频率）

---

## 3. 操作流程的差异

### 3.1 核心操作顺序的对比

| 步骤 | **Fourier 方法** | **驻波法** |
|:---:|:---|:---|
| **第 1 步** | 直接对整个**解** $u(x,t)$ 做 Fourier 变换 | 先求空间算子的**特征函数** $\phi_k(x)$ |
| **第 2 步** | PDE 自动变为关于 $t$ 的 ODE | 将解**假设**为 $u(x,t) = \sum T_k(t)\phi_k(x)$ |
| **第 3 步** | 在**频域**解单参数 ODE | 代入 PDE，利用正交性**分离**出关于 $T_k$ 的 ODE |
| **第 4 步** | 逆 Fourier 变换回到空域 | 直接写出级数解 |

### 3.2 关键差异解析

**差异 1：是否先求空间基底**

- **驻波法**：**必须先**求解空间特征值问题 (1.7)，得到 $\phi_k$ 后才能继续。这是"先求基底，再解时间"。
- **Fourier 方法**：**不需要先**求任何基底。直接对解做 Fourier 变换，平面波 $e^{i\xi \cdot x}$ 是"隐式"使用的——它们是所有平移不变算子的共同特征函数，无需额外计算。

> [!tip] 为什么 Fourier 方法不用"先求基底"？
> 因为全空间上 Laplacian 与平移可交换，Fourier 基 $e^{i\xi \cdot x}$ 是平移算子的特征函数，也是 Laplacian 的特征函数。这是全空间的几何对称性决定的——无需解任何边值问题，基底线索已隐含在"平面波"的选择中。

**差异 2：ODE 的线性性质**

两种方法最终都归结为解**二阶线性常微分方程**：

- Fourier 方法：$\hat{\nu}'' + a^2|\xi|^2 \hat{\nu} = 0$（参数 $\xi$ 连续）
- 驻波法：$T_k'' + a^2\lambda_k T_k = 0$（指标 $k$ 离散）

用户提到的"非线性 ODE"需要澄清：

> [!warning] 重要澄清
> 无论 Fourier 方法还是驻波法，波动方程代入后得到的都是**线性 ODE**，绝非非线性 ODE。
>
> 波动方程本身是线性的，两种方法都是在"线性叠加原理"框架下操作的：
> - 驻波法：假设解可以写成基底函数的线性组合 $u = \sum T_k(t) \phi_k(x)$
> - Fourier 方法：利用 Fourier 变换的线性性，将解分解为平面波的线性叠加
>
> "非线性"可能源于两种误解：
> 1. 混淆了"特征值问题"（空间边值问题，线性）与"时间 ODE"（也是线性）
> 2. 若处理**非线性**波动方程（如 $u_{tt} - \Delta u = u^3$），则两种方法都会失效——展开后会得到 $T_k$ 之间的**耦合非线性方程组**，而非独立的线性 ODE

**差异 3：解的适用范围**

- **驻波法**：严格依赖于边界条件。不同的边界条件（Dirichlet / Neumann / Robin）给出不同的特征函数 $\phi_k$ 和特征值 $\lambda_k$。
- **Fourier 方法**：不需要边界条件，但需要解在无穷远处"足够好"（如 $u \in L^2(\mathbb{R}^n)$ 或速降），以保证 Fourier 变换存在。

---

## 4. 非齐次方程的处理对比

### 4.1 非齐次波动方程（带外力项）

考虑：

$$
u_{tt} - a^2 \Delta \nu = f(x,t)
\tag{4.1}
$$

**Fourier 方法**：

变换后方程变为：

$$
\hat{\nu}'' + a^2|\xi|^2 \hat{\nu} = \hat{f}(\xi, t)
\tag{4.2}
$$

对每个 $\xi$，这是一个**非齐次线性 ODE**，可用常数变易法或 Duhamel 原理求解。

**驻波法**：

将外力展开：$f(x,t) = \sum_k f_k(t) \phi_k(x)$，其中 $f_k(t) = (f(\cdot, t), \phi_k)_{L^2}$。

代入后得到：

$$
T_k'' + a^2\lambda_k T_k = f_k(t)
\tag{4.3}
$$

对每个 $k$，这也是**非齐次线性 ODE**。

> [!note] 对比
> 两种方法处理非齐次项的方式完全平行：都是将外力"投影"到各自的基底上。
> - Fourier 方法：$\hat{f}(\xi, t) = \int f(x,t) e^{-i\xi \cdot x} dx$（连续投影）
> - 驻波法：$f_k(t) = \int_{\Omega} f(x,t) \phi_k(x) dx$（离散投影）

---

### 4.2 非齐次边界条件

**Fourier 方法**：

全空间问题没有边界条件。若要在半空间（如 $x > 0$）上使用 Fourier 方法，需要借助**反射原理**或**Fourier 正弦/余弦变换**，这已经超出了标准 Fourier 方法的范畴。

**驻波法**：

非齐次边界是驻波法的"主场"。通过辅助函数变换（如第08讲补充文档所述），将非齐次边界转化为非齐次方程 + 齐次边界，然后用上述方法求解。

> [!warning] 结论
> **非齐次边界条件时，驻波法远优于 Fourier 方法**。Fourier 方法天然不处理边界，而驻波法的核心正是利用边界条件构造基底。

---

## 5. 具体算例对比

### 5.1 一维弦振动（有界区域 $[0, l]$）

**驻波法**：

特征值问题：$-\phi'' = \lambda \phi$，$\phi(0) = \phi(l) = 0$

解得：$\lambda_k = (k\pi/l)^2$，$\phi_k(x) = \sin(k\pi x / l)$，$k = 1, 2, 3, \ldots$

解：$u(x,t) = \sum_{k=1}^{\infty} \left[ A_k \cos\frac{ak\pi t}{l} + B_k \sin\frac{ak\pi t}{l} \right] \sin\frac{k\pi x}{l}$

**Fourier 方法能否用？**

理论上可以将问题延拓到全空间（奇延拓），然后用 Fourier 变换。但这需要：
1. 构造适当的周期延拓
2. 处理边界条件带来的复杂性
3. 最终结果要限制回 $[0, l]$

这远不如驻波法直接。

### 5.2 全空间波动方程（$\mathbb{R}^n$）

**Fourier 方法**：

直接应用，如 §1.1 所示，一气呵成。

**驻波法能否用？**

不能直接使用。因为全空间没有离散特征值，也没有边界条件来"量子化"频率。必须借助**广义特征函数**（即 Fourier 方法本身），或者将有界区域的结果取极限 $l \to \infty$。

> [!motivation] 极限过渡
> 想象一维弦的长度 $l \to \infty$：
> - 离散频率 $k\pi/l$ 变得密集，趋于连续
> - Fourier 级数 $\sum_k$ 变为 Fourier 积分 $\int d\xi$
> - 特征函数 $\sin(k\pi x/l)$ 趋于平面波 $e^{i\xi x}$
>
> 这正是离散谱向连续谱过渡的直观图景。

---

## 6. 方法选择指南

### 6.1 何时用 Fourier 方法？

| 场景 | 原因 |
|:---|:---|
| **全空间 / 半空间** $\mathbb{R}^n$ | 没有边界，Fourier 变换自然适用 |
| **周期边界条件**（环面 $\mathbb{T}^n$） | Fourier 级数（离散版本）直接适用 |
| **需要显式解公式** | Kirchhoff 公式、Poisson 公式都可从 Fourier 方法导出 |
| **衰减估计 / 色散分析** | 驻相法、Strichartz 估计等工具依赖 Fourier 表示 |
| **系数为常数** | 变换后方程简单可解 |

### 6.2 何时用驻波法？

| 场景 | 原因 |
|:---|:---|
| **有界区域 + 边界条件** | 特征函数自然满足边界条件 |
| **需要理解共振 / 模态** | 每个特征函数对应一个"振动模态"，物理意义清晰 |
| **数值计算** | 截断级数即可得到近似解，计算稳定 |
| **能量估计 / 稳定性** | 特征函数展开便于分析能量在不同模态间的分布 |
| **边界条件非齐次** | 辅助函数 + 齐次化后，驻波法是标准工具 |

### 6.3 两种方法不可互换的情形

| 问题类型 | 适用方法 | 不适用方法的原因 |
|:---|:---:|:---|
| $\mathbb{R}^3$ 上波动方程 | Fourier | 驻波法：无边界，无离散谱 |
| $[0, l]$ 上弦振动 | 驻波法 | Fourier：边界条件难以自然嵌入 |
| 变系数方程 $u_{tt} - a(x)\Delta u = 0$ | 驻波法 / 其他 | Fourier：变换后方程不可解（$a(x)$ 与变换不交换）|
| 非线性方程 $u_{tt} - \Delta u = u^3$ | 能量方法 / 其他 | 两种方法都会失效（展开后耦合） |

---

## 7. 更深层的统一：自伴算子的谱定理

### 7.1 有限维回顾

在有限维空间中，对称矩阵 $A$ 可以对角化：

$$
A = \sum_{k=1}^{n} \lambda_k P_k
$$

其中 $\lambda_k$ 是特征值，$P_k$ 是到特征空间的投影。解方程 $x'' + Ax = 0$ 只需在每个特征方向上独立求解。

### 7.2 无穷维推广

自伴算子的谱定理将这一框架推广到无穷维 Hilbert 空间：

$$
(-\Delta) = \int_{\sigma(-\Delta)} \lambda \, dE(\lambda)
$$

其中 $dE(\lambda)$ 是**投影值测度**（spectral measure）。

- **离散谱情形**（有界区域）：$dE(\lambda) = \sum_k \delta(\lambda - \lambda_k) P_k$，其中 $P_k f = (f, \phi_k) \phi_k$
  - 这就是驻波法的数学基础

- **连续谱情形**（全空间）：$dE(\lambda)$ 是连续的，投影到"广义特征函数" $e^{i\xi \cdot x}$
  - 这就是 Fourier 方法的数学基础

> [!note] 结论
> Fourier 方法和驻波法不是"两种方法"，而是**谱定理的两种表现**：
> - 离散谱 $\Rightarrow$ 级数（驻波法）
> - 连续谱 $\Rightarrow$ 积分（Fourier 方法）
>
> 掌握这一统一视角，就能根据问题的几何结构（有界/无界、边界条件）自然选择最合适的工具。

---

## 8. 与已有讲义内容的衔接

| 已有讲义 | 方法类型 | 本节定位 |
|:---|:---:|:---|
| 第07讲：降维法 | 几何方法 | 不同思路，互补 |
| 第08讲§3：3D衰减估计 | Kirchhoff + 紧支集 | 不同思路，互补 |
| 第08讲§4-§8：能量方法 | 泛函分析 | 不同思路，互补 |
| 第09讲补充：驻相法 | Fourier 分析 | **Fourier 方法的渐近分析延伸** |
| 补充：非齐次 Cauchy 问题的 Fourier 解法 | **Fourier 方法** | 本节 §1.1 的详细展开 |
| 补充：非齐次边界 + 非齐次方程的驻波法 | **驻波法** | 本节 §1.2 的详细展开 |
| 补充：3D有界区域非齐次波动方程的驻波法 | **驻波法** | 本节 §1.2 的高维推广 |

---

## 总结

| 核心问题 | 答案 |
|:---|:---|
| Fourier 方法和驻波法的本质区别是什么？ | **谱的类型不同**：连续谱（积分）vs 离散谱（级数） |
| 为什么驻波法要先求空间基底？ | 有界区域的 Laplacian 有离散特征函数，必须先求出才能展开 |
| 为什么 Fourier 方法不用先求基底？ | 全空间的"平面波" $e^{i\xi \cdot x}$ 是隐含的广义特征函数，由平移对称性直接给出 |
| 两种方法得到的 ODE 是线性的吗？ | **都是线性的**。波动方程是线性 PDE，两种方法都不会引入非线性 |
| 哪种方法更适合非齐次边界？ | **驻波法**。Fourier 方法天然不处理边界 |
| 哪种方法更适合衰减估计？ | **Fourier 方法**。驻相法、色散估计等工具依赖 Fourier 表示 |

---

> **推荐阅读**：
> - L. C. Evans, *PDE*, Chapter 4（波动方程的 Fourier 方法与球平均法）
> - G. B. Folland, *Fourier Analysis and Its Applications*（Fourier 级数与变换的统一视角）
> - M. Reed \& B. Simon, *Methods of Modern Mathematical Physics I*（自伴算子的谱定理）
