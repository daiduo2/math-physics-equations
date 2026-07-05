# 第07讲：降维法与 Hadamard 方法

> [!motivation] 为什么需要降维法？
> 
> **背景回顾**：引理 4.2 的核心技巧是代换 $v = rM_u$，它将三维 Darboux 方程 $\partial_r^2 + \frac{2}{r}\partial_r$ 精确地化为一维波动方程。这一技巧的直接结果是 Kirchhoff 公式——三维波动方程初值问题的显式解。
> 
> **自然的追问**：二维波动方程能否用同样的方法求解？
> 
> 答案是**否定的**。二维 Darboux 算子为 $\partial_r^2 + \frac{1}{r}\partial_r$，无法通过 $v = rM_u$ 化简。更一般地，对于 $n$ 维 Darboux 算子 $\partial_r^2 + \frac{n-1}{r}\partial_r$，只有当 $n=3$ 时才能写成 $\frac{1}{r}\partial_r^2(r\cdot)$ 的形式。
> 
> | 维度 | Darboux 算子 | 能否化为一维波动方程 | 技巧 |
> |:---:|:---|:---:|:---|
> | $n=1$ | $\partial_r^2$ | 本身就是 | 无需技巧 |
> | $n=2$ | $\partial_r^2 + \frac{1}{r}\partial_r$ | **否** | 无简单多项式因子 |
> | $n=3$ | $\partial_r^2 + \frac{2}{r}\partial_r$ | **是** | $v = rM_u$ |
> | $n=4$ | $\partial_r^2 + \frac{3}{r}\partial_r$ | **否** | 无简单多项式因子 |
> 
> **Hadamard 的洞察**：既然二维"升不上去"，那就反过来——把二维波动方程**嵌入**到三维波动方程中，把二维解看作"与 $z$ 无关"的三维解。利用已经求出的三维 Kirchhoff 公式，再通过对称性"降"回二维。
> 
> 这一方法不仅解决了二维波动方程的显式求解，还深刻揭示了**奇数维与偶数维波动传播的本质差异**——惠更斯原理的成立与否。

---

## 1. 二维波动方程的困境

### 1.1 回顾三维的成功

三维波动方程初值问题：

$$
\begin{cases}
u_{tt} - a^2\Delta_3 u = 0, & (x,y,z) \in \mathbb{R}^3,\; t > 0 \\[6pt]
u|_{t=0} = \varphi(x,y,z), \quad u_t|_{t=0} = \psi(x,y,z)
\end{cases}
\tag{4.14}
$$

通过球平均 $M_u$ 和代换 $v = rM_u$，化为一维波动方程，最终得到 Kirchhoff 公式：

$$
u(x,y,z,t) = \frac{\partial}{\partial t}\left(\frac{1}{4\pi a^2 t}\iint_{S_{at}^M}\varphi\,dS\right) + \frac{1}{4\pi a^2 t}\iint_{S_{at}^M}\psi\,dS
\tag{4.30}
$$

### 1.2 二维的直接尝试为何失败

二维波动方程初值问题：

$$
\begin{cases}
u_{tt} - a^2(u_{xx} + u_{yy}) = 0, & (x,y) \in \mathbb{R}^2,\; t > 0 \\[6pt]
u|_{t=0} = \varphi(x,y), \quad u_t|_{t=0} = \psi(x,y)
\end{cases}
\tag{4.36--4.37}
$$

尝试同样的球平均法。定义二维球平均（圆周平均）：

$$
M_u(x,y,r,t) = \frac{1}{2\pi}\int_0^{2\pi} u(x+r\cos\theta, y+r\sin\theta, t)\,d\theta
$$

由引理 4.1（$n=2$ 情形），$M_u$ 满足 Darboux 方程：

$$
\frac{\partial^2 M_u}{\partial t^2} - a^2\left(\frac{\partial^2}{\partial r^2} + \frac{1}{r}\frac{\partial}{\partial r}\right)M_u = 0
\tag{$\star$}
$$

**关键障碍**：尝试代换 $v = rM_u$，计算 $\frac{\partial^2 v}{\partial r^2}$：

$$
v = rM_u \Rightarrow M_u = \frac{v}{r}
$$

$$
\frac{\partial M_u}{\partial r} = \frac{1}{r}\frac{\partial v}{\partial r} - \frac{v}{r^2}
$$

$$
\frac{\partial^2 M_u}{\partial r^2} = \frac{1}{r}\frac{\partial^2 v}{\partial r^2} - \frac{2}{r^2}\frac{\partial v}{\partial r} + \frac{2v}{r^3}
$$

代入 Darboux 算子：

$$
\frac{\partial^2 M_u}{\partial r^2} + \frac{1}{r}\frac{\partial M_u}{\partial r} = \frac{1}{r}\frac{\partial^2 v}{\partial r^2} - \frac{2}{r^2}\frac{\partial v}{\partial r} + \frac{2v}{r^3} + \frac{1}{r}\left(\frac{1}{r}\frac{\partial v}{\partial r} - \frac{v}{r^2}\right)
$$

$$
= \frac{1}{r}\frac{\partial^2 v}{\partial r^2} - \frac{1}{r^2}\frac{\partial v}{\partial r} + \frac{v}{r^3}
$$

这**不是** $\frac{1}{r}\frac{\partial^2 v}{\partial r^2}$ 的形式，而是含有额外的 $-\frac{1}{r^2}\partial_r v + \frac{v}{r^3}$ 项。

对比 $n=3$ 的情形，$v = rM_u$ 时：

$$
\frac{\partial^2 M_u}{\partial r^2} + \frac{2}{r}\frac{\partial M_u}{\partial r} = \frac{1}{r}\frac{\partial^2 v}{\partial r^2}
$$

恰好消去了所有额外项。

**深层原因**：Darboux 算子可以写成

$$
\partial_r^2 + \frac{n-1}{r}\partial_r = \frac{1}{r^{n-1}}\partial_r(r^{n-1}\partial_r)
$$

当 $n=3$ 时，$r^{n-1} = r^2$，可以进一步分解：

$$
\frac{1}{r^2}\partial_r(r^2\partial_r) = \frac{1}{r}\partial_r^2(r\cdot)
$$

这是因为 $r^2\partial_r = r \cdot (r\partial_r)$，而 $r\partial_r(r\cdot) = r^2\partial_r + r\cdot$，使得两次作用后恰好产生 $r^2$ 的因子。这一代数结构在 $n \neq 3$ 时不存在。

因此：

> 对 $n=2$，不存在多项式因子 $r^k$ 使得 Darboux 方程化为一维波动方程。$n=3$ 是唯一能这样做的整数维度（除 $n=1$ 本身 trivial 的情形外）。

这正是引理 4.2 中 $v = rM_u$ 技巧在二维失效的代数根源。

---

## 2. Hadamard 降维法的核心思想

### 2.1 基本观察：升维

设 $u(x,y,t)$ 是二维波动方程 (4.36) 的解。定义三维函数：

$$
\tilde{u}(x,y,z,t) \equiv u(x,y,t)
$$

即 $\tilde{u}$ **不依赖于 $z$**。

**验证**：$\tilde{u}$ 满足三维波动方程

$$
\tilde{u}_{tt} = u_{tt} = a^2(u_{xx} + u_{yy}) = a^2(\tilde{u}_{xx} + \tilde{u}_{yy} + \tilde{u}_{zz})
$$

因为 $\tilde{u}_{zz} = 0$。因此 $\tilde{u}$ 是三维波动方程的解，初始条件为：

$$
\tilde{u}|_{t=0} = \varphi(x,y), \quad \tilde{u}_t|_{t=0} = \psi(x,y)
\tag{4.38--4.39}
$$

其中 $\varphi, \psi$ 也视为与 $z$ 无关的三元函数。

### 2.2 关键事实：不依赖 $z$ 的初始条件保持不依赖 $z$

**为什么 $\tilde{u}$ 在演化过程中始终保持与 $z$ 无关？**

这可以通过波动方程的**平移不变性**和**唯一性定理**严格证明。

**步骤一：平移不变性**

波动方程 (4.14) 的系数是常数，因此方程在 $z$ 方向平移下不变。具体地：若 $u(x,y,z,t)$ 是解，则对任意固定的 $h \in \mathbb{R}$，函数

$$
u_h(x,y,z,t) := u(x,y,z+h,t)
$$

也是解。验证直接：$u$ 满足 $u_{tt} = a^2\Delta u$，则

$$
\frac{\partial^2 u_h}{\partial t^2}(x,y,z,t) = \frac{\partial^2 u}{\partial t^2}(x,y,z+h,t) = a^2\Delta u(x,y,z+h,t) = a^2\Delta u_h(x,y,z,t)
$$

**步骤二：应用唯一性**

考虑两个解：$\tilde{u}(x,y,z,t)$ 和 $\tilde{u}(x,y,z+h,t)$（后者是前者的 $z$ 平移）。

在 $t=0$ 时：

$$
\tilde{u}(x,y,z,0) = \varphi(x,y), \quad \tilde{u}(x,y,z+h,0) = \varphi(x,y)
$$

$$
\tilde{u}_t(x,y,z,0) = \psi(x,y), \quad \tilde{u}_t(x,y,z+h,0) = \psi(x,y)
$$

两者初值完全相同。由波动方程初值问题解的**唯一性**（可由 Kirchhoff 公式或能量方法证明），两个解在所有时刻必须重合：

$$
\tilde{u}(x,y,z+h,t) = \tilde{u}(x,y,z,t), \quad \forall h, \; \forall t \geq 0
$$

**结论**：$\tilde{u}$ 永远与 $z$ 无关。

> [!note] 这一论证的精妙之处在于：我们没有求解任何方程，只是利用了波动方程的**结构性质**（平移不变性 + 唯一性），就得出了"$z$-无关性保持"的结论。这是 PDE 理论中典型的**先验论证**。


### 2.3 降维：对 Kirchhoff 公式取"$z$ 无关"的特例

既然 $\tilde{u}$ 满足三维波动方程，就可以套用 Kirchhoff 公式 (4.30)。但 $\tilde{u}$ 的特殊之处在于：**初始数据 $\varphi, \psi$ 不依赖于 $z$**。这一对称性将使得 Kirchhoff 公式中的球面积分可以化简为圆盘上的面积分。

> [!abstract] 核心策略
> 对三维 Kirchhoff 公式中的球面 $S_{at}^M$（$M=(x,y,z)$）上的积分，利用 $\varphi, \psi$ 不依赖于 $z$ 的性质，将上下半球的积分投影到 $xy$ 平面上，叠加后得到二维公式。

---

## 3. 严格推导：从 Kirchhoff 公式到二维 Poisson 公式

### 3.1 Kirchhoff 公式的初始形式

对 $\tilde{u}(x,y,z,t)$ 应用 Kirchhoff 公式。为简化记号，取 $z=0$（因为 $\tilde{u}$ 与 $z$ 无关，这不失一般性），则 $M = (x,y,0)$。

$$
\tilde{u}(x,y,0,t) = \frac{\partial}{\partial t}\left(\frac{1}{4\pi a^2 t}\iint_{S_{at}^M}\varphi(\xi,\eta)\,dS\right) + \frac{1}{4\pi a^2 t}\iint_{S_{at}^M}\psi(\xi,\eta)\,dS
$$

其中 $S_{at}^M$ 是以 $(x,y,0)$ 为心、半径为 $at$ 的球面：

$$
(\xi-x)^2 + (\eta-y)^2 + \zeta^2 = a^2t^2
$$

### 3.2 球面到平面的投影

球面 $S_{at}^M$ 在 $xy$ 平面（$\zeta = 0$）上的投影是圆盘：

$$
\Sigma_{at}^M: \quad (\xi-x)^2 + (\eta-y)^2 \leq a^2t^2
$$

对于圆盘上的每一点 $(\xi,\eta)$，球面上有两个对应点（上半球和下半球）：

$$
\zeta = \pm\sqrt{a^2t^2 - (\xi-x)^2 - (\eta-y)^2}
$$

### 3.3 面积元的关系

这是推导中最关键的几何计算。设 $dS$ 是球面上的面积元，$d\sigma = d\xi d\eta$ 是 $xy$ 平面上的面积元。

**几何关系**：面积元的投影满足

$$
d\sigma = dS \cdot |\cos\gamma|
$$

其中 $\gamma$ 是球面法向与 $z$ 轴的夹角。

**为什么是 $|\cos\gamma|$？**

考虑球面上的一个微小面积元 $dS$，其法向为 $\mathbf{n}$。当投影到 $xy$ 平面时，投影面积元 $d\sigma$ 与原始面积元的关系由法向与投影方向（$z$ 轴）的夹角决定。

设 $dS$ 在 $xy$ 平面上的投影为 $d\sigma$。若球面元近似为平面元，则投影面积 = 原始面积 $\times$ 法向与投影方向夹角的余弦。即：

$$
d\sigma = dS \cdot |\mathbf{n} \cdot \mathbf{e}_z| = dS \cdot |\cos\gamma|
$$

**计算 $\cos\gamma$**

球面 $(\xi-x)^2 + (\eta-y)^2 + \zeta^2 = a^2t^2$ 可写成 $F(\xi,\eta,\zeta) = 0$，其中

$$
F(\xi,\eta,\zeta) = (\xi-x)^2 + (\eta-y)^2 + \zeta^2 - a^2t^2
$$

梯度（即法向方向）：

$$
\nabla F = (2(\xi-x), 2(\eta-y), 2\zeta)
$$

单位外法向：

$$
\mathbf{n} = \frac{\nabla F}{|\nabla F|} = \frac{(\xi-x, \eta-y, \zeta)}{\sqrt{(\xi-x)^2 + (\eta-y)^2 + \zeta^2}} = \frac{(\xi-x, \eta-y, \zeta)}{at}
$$

（最后一步利用了球面方程：$(\xi-x)^2 + (\eta-y)^2 + \zeta^2 = a^2t^2$）

因此：

$$
\cos\gamma = \mathbf{n} \cdot \mathbf{e}_z = \frac{\zeta}{at}
$$

对于上半球（$\zeta > 0$）：

$$
\zeta = \sqrt{a^2t^2 - (\xi-x)^2 - (\eta-y)^2}
$$

对于下半球（$\zeta < 0$）：

$$
\zeta = -\sqrt{a^2t^2 - (\xi-x)^2 - (\eta-y)^2}
$$

取绝对值后统一为：

$$
|\cos\gamma| = \frac{\sqrt{a^2t^2 - (\xi-x)^2 - (\eta-y)^2}}{at}
$$

**面积元公式**

由 $d\sigma = dS \cdot |\cos\gamma|$，解出：

$$
dS = \frac{d\sigma}{|\cos\gamma|} = \frac{at}{\sqrt{a^2t^2 - (\xi-x)^2 - (\eta-y)^2}}\,d\xi d\eta
$$

> [!tip] Jacobian 的解释
> 因子 $\frac{at}{\sqrt{a^2t^2-r^2}}$ 正是从球面坐标 $(\theta,\varphi)$ 到平面坐标 $(\xi,\eta)$ 的 Jacobian 行列式的绝对值。在圆盘边界 $r = at$ 处，$\cos\gamma = 0$，Jacobian 趋于无穷——这正是球面"立起来"与投影平面垂直的位置。


### 3.4 积分的化简

现在处理 Kirchhoff 公式中的每一项。Kirchhoff 公式有两项：

$$
\tilde{u} = \underbrace{\frac{\partial}{\partial t}\left(\frac{1}{4\pi a^2 t}\iint_{S_{at}^M}\varphi\,dS\right)}_{\text{第一项}} + \underbrace{\frac{1}{4\pi a^2 t}\iint_{S_{at}^M}\psi\,dS}_{\text{第二项}}
$$

#### 第二项的处理（不含 $\partial_t$）

先处理不含 $\frac{\partial}{\partial t}$ 的 $\psi$ 项：

$$
I_\psi := \frac{1}{4\pi a^2 t}\iint_{S_{at}^M}\psi(\xi,\eta)\,dS
$$

将上半球 $S^+$ 和下半球 $S^-$ 的积分分别投影到圆盘 $\Sigma_{at}^M$：

$$
\iint_{S_{at}^M}\psi\,dS = \iint_{S^+}\psi\,dS + \iint_{S^-}\psi\,dS
$$

对于上半球（$\zeta > 0$），由面积元关系：

$$
\iint_{S^+}\psi\,dS = \iint_{\Sigma_{at}^M}\psi(\xi,\eta)\frac{at}{\sqrt{a^2t^2 - r^2}}\,d\xi d\eta
$$

其中 $r^2 = (\xi-x)^2 + (\eta-y)^2$。

对于下半球（$\zeta < 0$），$|\cos\gamma|$ 相同（因为只与 $\zeta^2$ 有关），被积函数 $\psi(\xi,\eta)$ 也相同（因为 $\psi$ 不依赖 $\zeta$）：

$$
\iint_{S^-}\psi\,dS = \iint_{\Sigma_{at}^M}\psi(\xi,\eta)\frac{at}{\sqrt{a^2t^2 - r^2}}\,d\xi d\eta
$$

**上下半球贡献相同**，因此：

$$
\iint_{S_{at}^M}\psi\,dS = 2at\iint_{\Sigma_{at}^M}\frac{\psi(\xi,\eta)}{\sqrt{a^2t^2 - r^2}}\,d\xi d\eta
$$

代回 $I_\psi$：

$$
I_\psi = \frac{2at}{4\pi a^2 t}\iint_{\Sigma_{at}^M}\frac{\psi(\xi,\eta)}{\sqrt{a^2t^2 - r^2}}\,d\xi d\eta = \frac{1}{2\pi a}\iint_{\Sigma_{at}^M}\frac{\psi(\xi,\eta)}{\sqrt{a^2t^2 - r^2}}\,d\xi d\eta
$$

#### 第一项的处理（含 $\partial_t$）

第一项更复杂，因为 $\frac{\partial}{\partial t}$ 作用于积分，而积分的上下限和被积函数都依赖于 $t$。

定义：

$$
\Phi(t) := \frac{1}{4\pi a^2 t}\iint_{S_{at}^M}\varphi(\xi,\eta)\,dS
$$

利用刚才对 $\psi$ 项的同样计算（只是把 $\psi$ 换成 $\varphi$）：

$$
\Phi(t) = \frac{1}{2\pi a}\iint_{\Sigma_{at}^M}\frac{\varphi(\xi,\eta)}{\sqrt{a^2t^2 - r^2}}\,d\xi d\eta
$$

因此：

$$
\frac{\partial}{\partial t}\Phi(t) = \frac{\partial}{\partial t}\left(\frac{1}{2\pi a}\iint_{\Sigma_{at}^M}\frac{\varphi(\xi,\eta)}{\sqrt{a^2t^2 - r^2}}\,d\xi d\eta\right)
$$

这里 $\frac{\partial}{\partial t}$ 作用于一个**含参积分**：积分区域 $\Sigma_{at}^M$ 的半径 $at$ 依赖于 $t$，被积函数的分母 $\sqrt{a^2t^2-r^2}$ 也依赖于 $t$。

### 3.5 最终公式

综合以上结果，二维波动方程的解为：

$$
\boxed{u(x,y,t) = \frac{\partial}{\partial t}\left(\frac{1}{2\pi a}\iint_{\Sigma_{at}^M}\frac{\varphi(\xi,\eta)}{\sqrt{a^2t^2 - (\xi-x)^2 - (\eta-y)^2}}\,d\xi d\eta\right) + \frac{1}{2\pi a}\iint_{\Sigma_{at}^M}\frac{\psi(\xi,\eta)}{\sqrt{a^2t^2 - (\xi-x)^2 - (\eta-y)^2}}\,d\xi d\eta}
\tag{4.40}
$$

这就是**二维波动方程的 Poisson 公式**。

---

## 4. 技术细节补充

### 4.1 奇性因子 $\frac{1}{\sqrt{a^2t^2 - r^2}}$ 的来源

公式 (4.40) 中出现了因子 $\frac{1}{\sqrt{a^2t^2 - r^2}}$，它在圆盘边界 $r = at$ 处有**奇性**。这个奇性的几何来源是：

- 在圆盘中心 $r=0$ 处，球面的法向与 $z$ 轴平行（$\gamma = 0$），投影关系最"正常"
- 在圆盘边界 $r = at$ 处，球面的法向与 $z$ 轴垂直（$\gamma = \pi/2$），此时投影"压缩"趋于无穷

数学上，这正是 $dS = \frac{d\sigma}{|\cos\gamma|}$ 在 $\cos\gamma \to 0$ 时的表现。

### 4.2 为什么二维公式涉及整个圆盘而非圆周

对比三维和二维的公式：

| 维度 | 公式类型 | 依赖区域 |
|:---:|:---|:---|
| 3D | Kirchhoff | **球面** $S_{at}^M$（2维曲面） |
| 2D | Poisson | **圆盘** $\Sigma_{at}^M$（2维区域） |

三维的依赖区域是**球面**（边界），二维的依赖区域是**圆盘**（内部+边界）。这一差异的根源在于：

- 三维 Kirchhoff 公式本身就是对**球面**的积分
- 降维过程中，球面投影到平面覆盖了**整个圆盘**，不只是边界圆周

### 4.3 公式 (4.40) 的极坐标形式

教材将 (4.40) 写成极坐标形式。令：

$$
\xi = x + r\cos\theta, \quad \eta = y + r\sin\theta
$$

**坐标变换**

- 原变量：$(\xi, \eta) \in \Sigma_{at}^M$，即 $(\xi-x)^2 + (\eta-y)^2 \leq a^2t^2$
- 新变量：$(r, \theta)$，其中 $0 \leq r \leq at$，$0 \leq \theta \leq 2\pi$

Jacobian 行列式：

$$
d\xi d\eta = \left|\frac{\partial(\xi,\eta)}{\partial(r,\theta)}\right|drd\theta = r\,drd\theta
$$

（因为 $\frac{\partial\xi}{\partial r} = \cos\theta$，$\frac{\partial\xi}{\partial\theta} = -r\sin\theta$，$\frac{\partial\eta}{\partial r} = \sin\theta$，$\frac{\partial\eta}{\partial\theta} = r\cos\theta$，行列式 $= r\cos^2\theta + r\sin^2\theta = r$）

**代入 (4.40)**

分母：$\sqrt{a^2t^2 - (\xi-x)^2 - (\eta-y)^2} = \sqrt{a^2t^2 - r^2}$

被积函数：$\varphi(\xi,\eta) = \varphi(x+r\cos\theta, y+r\sin\theta)$

积分区域变为 $0 \leq r \leq at$，$0 \leq \theta \leq 2\pi$：

$$
u(x,y,t) = \frac{1}{2\pi a}\left[\frac{\partial}{\partial t}\int_0^{at}\int_0^{2\pi}\frac{\varphi(x+r\cos\theta, y+r\sin\theta)}{\sqrt{a^2t^2-r^2}}r\,d\theta dr + \int_0^{at}\int_0^{2\pi}\frac{\psi(x+r\cos\theta, y+r\sin\theta)}{\sqrt{a^2t^2-r^2}}r\,d\theta dr\right]
\tag{4.40'}
$$

**积分收敛性验证**

在 $r = at$ 处，被积函数含有 $\frac{r}{\sqrt{a^2t^2-r^2}}$，看似有奇性。但：

$$
\int_0^{at}\frac{r}{\sqrt{a^2t^2-r^2}}\,dr = \left[-\sqrt{a^2t^2-r^2}\right]_0^{at} = at
$$

积分收敛。更一般地，对任何有界连续函数 $g(r)$：

$$
\int_0^{at}\frac{rg(r)}{\sqrt{a^2t^2-r^2}}\,dr
$$

令 $r = at\sin\phi$，$dr = at\cos\phi\,d\phi$，当 $r: 0 \to at$ 时 $\phi: 0 \to \pi/2$：

$$
= \int_0^{\pi/2}\frac{at\sin\phi \cdot g(at\sin\phi) \cdot at\cos\phi}{at\cos\phi}\,d\phi = at\int_0^{\pi/2}g(at\sin\phi)\sin\phi\,d\phi
$$

这是一个正常积分，因为 $\sin\phi$ 在 $[0, \pi/2]$ 上有界。

---

## 5. 直观解释：奇偶维度与惠更斯原理

### 5.1 从公式看依赖区域

**三维（奇数维 $\geq 3$）**：

Kirchhoff 公式 (4.30) 中，$u(x,t)$ 只依赖于**球面** $S_{at}^M$ 上的初值。这意味着：

> 若初始扰动集中在某有界区域 $\Omega$ 内，则在时刻 $t$，空间中的点 $M$ 感受到扰动当且仅当球面 $S_{at}^M$ 与 $\Omega$ 相交。

一旦球面完全掠过 $\Omega$，该点的扰动就**立即停止**。

**二维（偶数维）**：

Poisson 公式 (4.40) 中，$u(x,y,t)$ 依赖于**整个圆盘** $\Sigma_{at}^M$ 内的初值。这意味着：

> 在时刻 $t$，点 $M$ 感受到的扰动来自圆盘内**所有**初始数据，不仅仅是边界。

即使圆盘的边界已经掠过扰动源，圆盘内部仍然包含扰动源的"历史信息"，因此扰动**不会立即停止**。

### 5.2 惠更斯原理的数学表述

> **惠更斯原理**：波的传播有清晰的前阵面和后阵面。波前到达后，扰动立即停止。

| 维度 | 惠更斯原理 | 前阵面 | 后阵面 | 物理例子 |
|:---:|:---:|:---:|:---:|:---|
| 1D | 不成立 | 有 | 无 | 弦振动有持续效应 |
| 2D | 不成立 | 有 | 无 | 水面波有涟漪 |
| 3D | **成立** | 有 | **有** | 声音清晰可辨 |
| $n \geq 3$ 奇数 | **成立** | 有 | **有** | — |
| $n \geq 2$ 偶数 | 不成立 | 有 | 无 | — |

> [!note] 一般结论
> 可以严格证明：在空间维数 $n$ 为奇数（$n \geq 3$）时，波动方程满足惠更斯原理；当 $n$ 为偶数时，总有波的弥散现象（后效）。

### 5.3 物理直觉

- **声音（三维）**：你在房间里拍手，听到的是清脆的一声。声波前到达你的耳朵后，声波立即离开，没有持续回响（忽略房间反射）。
- **水波（二维近似）**：往池塘里扔一块石头，涟漪会持续扩散并震荡。即使石头造成的初始扰动已经停止，水面上的每一点仍会继续感受到来自圆盘内各点的"后效"。
- **弦振动（一维）**：拨动琴弦后，振动会持续传播和反射，没有"后阵面"的概念。

---

## 6. 非齐次波动方程的求解：齐次化原理与推迟势

> [!motivation] 从齐次到非齐次
> 前面的 Kirchhoff 公式 (4.30) 解决了**齐次**波动方程的 Cauchy 问题。但实际问题中往往存在持续的外力作用（如声波在介质中遇到扰动源）。如何把齐次问题的解法推广到非齐次情形？
>
> 教材 §4 第 5 段给出的答案是**齐次化原理**（Duhamel 原理）：把持续外力分解为一系列"瞬时脉冲"，对每个脉冲用 Kirchhoff 公式求解，再对时间积分叠加。

---

### 6.1 问题设定

三维非齐次波动方程 Cauchy 问题：

$$
\begin{cases}
u_{tt} - a^2\Delta u = f(x,y,z,t), & (x,y,z) \in \mathbb{R}^3,\; t > 0 \\[6pt]
u|_{t=0} = 0, \quad u_t|_{t=0} = 0
\end{cases}
\tag{4.41--4.43}
$$

（先考虑零初值情形，非零初值可通过叠加齐次问题的解处理。）

---

### 6.2 齐次化原理的推导

**核心思想**：外力 $f(x,t)$ 可以看作一系列瞬时脉冲的叠加。对固定的时刻 $\tau \geq 0$，考虑一个"脉冲"：在 $t = \tau$ 时刻给系统一个初速度 $f(x,\tau)$，然后让系统自由演化。

**步骤一：定义脉冲响应 $w(x,t;\tau)$**

对每个参数 $\tau \geq 0$，设 $w(x,t;\tau)$ 满足齐次波动方程：

$$
\begin{cases}
w_{tt} - a^2\Delta w = 0, & t > \tau \\[4pt]
w|_{t=\tau} = 0, \quad w_t|_{t=\tau} = f(x,y,z,\tau)
\end{cases}
\tag{4.44--4.45}
$$

注意：初值给在 $t = \tau$ 而非 $t = 0$。通过时间平移 $t' = t - \tau$，这等价于标准的齐次 Cauchy 问题。

**步骤二：叠加脉冲响应**

定义：

$$
u(x,t) = \int_0^t w(x,t;\tau)\,d\tau
\tag{4.46}
$$

**验证 $u$ 满足初始条件 (4.43)**：

- $u|_{t=0} = \int_0^0 w(\cdot;\tau)\,d\tau = 0$ ✓

- 对 $t$ 求导（含参积分求导 + Leibniz 法则）：

$$
u_t(x,t) = w(x,t;t) + \int_0^t \frac{\partial w}{\partial t}(x,t;\tau)\,d\tau
$$

由 $w|_{t=\tau} = 0$，即 $w(x,\tau;\tau) = 0$，所以 $w(x,t;t) = 0$。因此：

$$
u_t(x,t) = \int_0^t \frac{\partial w}{\partial t}(x,t;\tau)\,d\tau
$$

令 $t = 0$：$u_t|_{t=0} = \int_0^0 = 0$ ✓

**验证 $u$ 满足方程 (4.41)**：

对 $u_t$ 再求导：

$$
u_{tt}(x,t) = \frac{\partial w}{\partial t}(x,t;t) + \int_0^t \frac{\partial^2 w}{\partial t^2}(x,t;\tau)\,d\tau
$$

由 $w_t|_{t=\tau} = f(x,\tau)$，即 $\frac{\partial w}{\partial t}(x,\tau;\tau) = f(x,\tau)$，所以：

$$
u_{tt}(x,t) = f(x,t) + \int_0^t \frac{\partial^2 w}{\partial t^2}(x,t;\tau)\,d\tau
$$

又 $\Delta u(x,t) = \int_0^t \Delta w(x,t;\tau)\,d\tau$（积分与 Laplacian 交换），故：

$$
u_{tt} - a^2\Delta u = f(x,t) + \int_0^t \left[\frac{\partial^2 w}{\partial t^2} - a^2\Delta w\right]d\tau = f(x,t) + 0 = f(x,t)
$$

最后一步利用了 $w$ 满足齐次波动方程。

> [!tip] 齐次化原理的物理图像
> 把外力 $f(x,t)$ 想象成一系列"敲击"：在 $t = \tau$ 时刻，系统受到一个冲量 $f(x,\tau)$，随后自由振动。$w(x,t;\tau)$ 是第 $\tau$ 次敲击的响应。由于方程是线性的，总响应等于所有敲击响应的叠加（积分）。

---

### 6.3 从齐次化原理到推迟势公式

**步骤一：写出脉冲响应 $w$ 的 Kirchhoff 公式**

对 $w(x,t;\tau)$，初值为 $w|_{t=\tau} = 0$，$w_t|_{t=\tau} = f(x,\tau)$。由 Kirchhoff 公式 (4.30)，在 $t > \tau$ 时：

$$
w(x,t;\tau) = \frac{\partial}{\partial t}\left(\frac{1}{4\pi a^2(t-\tau)}\iint_{S_{a(t-\tau)}^x} 0 \cdot dS\right) + \frac{1}{4\pi a^2(t-\tau)}\iint_{S_{a(t-\tau)}^x} f(\xi,\eta,\zeta,\tau)\,dS_\xi
$$

第一项为零（因为 $w|_{t=\tau} = 0$，对应 $\varphi = 0$）。因此：

$$
w(x,t;\tau) = \frac{1}{4\pi a^2(t-\tau)}\iint_{|\xi - x| = a(t-\tau)} f(\xi,\tau)\,dS_\xi
$$

**步骤二：代入叠加公式 (4.46)**

$$
u(x,t) = \int_0^t \frac{1}{4\pi a^2(t-\tau)}\iint_{|\xi - x| = a(t-\tau)} f(\xi,\tau)\,dS_\xi d\tau
$$

**步骤三：变量替换 $\tau \to r$**

令 $r = a(t-\tau)$，即 $\tau = t - \frac{r}{a}$，$d\tau = -\frac{dr}{a}$。

当 $\tau: 0 \to t$ 时，$r: at \to 0$。交换积分上下限消去负号：

$$
u(x,t) = \int_0^{at} \frac{1}{4\pi a^2 \cdot \frac{r}{a}}\iint_{|\xi - x| = r} f\left(\xi, t - \frac{r}{a}\right)dS_\xi \frac{dr}{a} = \frac{1}{4\pi a^2}\int_0^{at} \frac{1}{r}\iint_{|\xi - x| = r} f\left(\xi, t - \frac{r}{a}\right)dS_\xi dr
$$

**步骤四：球面积分化为体积分**

对固定的 $r$，$\iint_{|\xi - x| = r}$ 是对半径为 $r$ 的球面的积分。对 $r$ 从 $0$ 到 $at$ 积分，恰好覆盖以 $x$ 为中心、半径为 $at$ 的整个球体 $B_{at}^x$：

$$
\int_0^{at} \iint_{|\xi - x| = r} \left[\cdots\right] dS_\xi dr = \iiint_{|\xi - x| \leq at} \left[\cdots\right] d\xi
$$

这正是球坐标下的体积分（$d\xi = dS_\xi \cdot dr$）。因此：

$$
\boxed{u(x,t) = \frac{1}{4\pi a^2}\iiint_{|\xi - x| \leq at} \frac{f\left(\xi, t - \frac{|\xi - x|}{a}\right)}{|\xi - x|}\,d\xi}
\tag{4.47}
$$

这就是著名的**推迟势**（retarded potential）公式。

---

### 6.4 推迟势的物理意义

$$
u(x,t) = \frac{1}{4\pi a^2}\iiint_{|\xi - x| \leq at} \frac{f\left(\xi, t - \frac{r}{a}\right)}{r}\,d\xi, \quad r = |\xi - x|
$$

**关键观察**：

1. **积分区域**：以 $x$ 为中心、半径为 $at$ 的球体（而非球面）。这是因为外力 $f$ 在整个空间-时间中持续作用，影响来自"历史"中的每个时空点。

2. **推迟时间**：$t - \frac{r}{a}$。点 $\xi$ 处的外力在时刻 $t - \frac{r}{a}$ 发出影响，以速度 $a$ 传播，恰好在时刻 $t$ 到达点 $x$。这就是"推迟"的含义——信息传播需要时间。

3. **$\frac{1}{r}$ 因子**：来源于 Kirchhoff 公式中的球面积分。它与三维 Laplace 方程的基本解有关（$\frac{1}{4\pi r}$ 是 $-\Delta$ 在 $\mathbb{R}^3$ 中的基本解）。

4. **与齐次方程的对比**：

| | 齐次方程 (Kirchhoff) | 非齐次方程 (推迟势) |
|:---:|:---|:---|
| 积分区域 | **球面** $|\xi - x| = at$ | **球体** $|\xi - x| \leq at$ |
| 被积函数 | 初值 $\varphi, \psi$ | 外力 $f(\xi, t - r/a)$ |
| 时间依赖 | 仅初值在 $t=0$ | 所有"历史"时刻 $t - r/a$ |
| 物理图像 | 初始脉冲传播 | 持续源 + 传播延迟 |

---

### 6.5 降维法对非齐次方程的应用

降维法不仅适用于齐次方程，也适用于非齐次方程。但这里的推导需要比齐次情形更仔细。

#### 6.5.1 为什么不能直接从推迟势降维？

若试图对推迟势 (4.47) 直接令 $z=0$、对 $\zeta$ 积分，会遇到一个关键障碍：推迟势中的被积函数为

$$
\frac{f(\xi,\eta,\; t - \frac{1}{a}\sqrt{\rho^2+\zeta^2})}{\sqrt{\rho^2+\zeta^2}}, \quad \rho^2=(x-\xi)^2+(y-\eta)^2
$$

虽然 $f$ 作为二元函数不显含 $\zeta$，但它的**第三个自变量**（推迟时间 $t - \frac{1}{a}\sqrt{\rho^2+\zeta^2}$）仍然依赖于 $\zeta$（通过球面距离 $r=\sqrt{\rho^2+\zeta^2}$）。因此 $f$ **不能**直接提到 $\zeta$ 积分号外——除非 $f$ 对时间变量是常数，而这对一般外力不成立。

**结论**：从推迟势直接对 $z$ 积分降维，对一般的 $f(x,y,t)$ 是走不通的。

#### 6.5.2 正确的降维路径：齐次化原理 + Kirchhoff 公式

**步骤一：脉冲响应的 Kirchhoff 公式**

对齐次化原理中的脉冲响应 $w(x,t;\tau)$，初位移为 $0$、初速度为 $f(x,y,\tau)$。由 Kirchhoff 公式：

$$
w(x,y,z,t;\tau) = \frac{1}{4\pi a^2(t-\tau)}\iint_{S_{a(t-\tau)}} f(\xi,\eta,\tau)\,dS
$$

注意：这里的 $f$ **不依赖于 $\zeta$**，且积分是在以 $(x,y,z)$ 为中心、半径为 $a(t-\tau)$ 的**球面**上。

**步骤二：球面积分投影到 $xy$ 平面**

这正是齐次 Kirchhoff 公式降维时做过的操作。由于 $f$ 与 $z$ 无关，上下半球的被积函数相同，投影叠加得：

$$
\iint_{S_{a(t-\tau)}} f(\xi,\eta,\tau)\,dS = 2a(t-\tau)\iint_{\rho\leq a(t-\tau)} \frac{f(\xi,\eta,\tau)}{\sqrt{a^2(t-\tau)^2-\rho^2}}\,d\xi d\eta
$$

（面积元 $dS = \frac{a(t-\tau)}{\sqrt{a^2(t-\tau)^2-\rho^2}}d\xi d\eta$，推导与 §3.4 完全相同。）

代回 $w$：

$$
w(x,y,z,t;\tau) = \frac{1}{2\pi a}\iint_{\rho\leq a(t-\tau)} \frac{f(\xi,\eta,\tau)}{\sqrt{a^2(t-\tau)^2-\rho^2}}\,d\xi d\eta
$$

结果已与 $z$ 无关。

**步骤三：对 $\tau$ 积分（齐次化原理）**

$$
\boxed{u(x,y,t) = \frac{1}{2\pi a}\int_0^t \iint_{\rho\leq a(t-\tau)} \frac{f(\xi,\eta,\tau)}{\sqrt{a^2(t-\tau)^2-\rho^2}}\,d\xi d\eta\,d\tau}
\tag{6.1}
$$

这就是**二维非齐次波动方程的解**。它与二维 Poisson 公式 (4.40') 的结构一致：分母都含有 $\sqrt{a^2(t-\tau)^2-\rho^2}$，积分区域是圆盘。

**步骤四：换元 $r = a(t-\tau)$，写成"圆盘积分"形式**

与三维推迟势的推导类似，对 (6.1) 中的 $\tau$ 做换元。令 $r = a(t-\tau)$，则 $\tau = t - r/a$，$d\tau = -dr/a$。

当 $\tau = 0$ 时，$r = at$；当 $\tau = t$ 时，$r = 0$。

$$\int_0^t \cdots d\tau = \int_{at}^0 \cdots \left(-\frac{dr}{a}\right) = \frac{1}{a}\int_0^{at} \cdots dr$$

代入 (6.1)：

$$
u(x,y,t) = \frac{1}{2\pi a} \cdot \frac{1}{a} \int_0^{at} \iint_{\rho\leq r} \frac{f(\xi,\eta, t-r/a)}{\sqrt{r^2-\rho^2}}\,d\xi d\eta\,dr$$

$$
= \frac{1}{2\pi a^2} \int_0^{at} \iint_{\rho\leq r} \frac{f(\xi,\eta, t-r/a)}{\sqrt{r^2-\rho^2}}\,d\xi d\eta\,dr
\tag{6.1'}
$$

**交换积分顺序**：积分区域是 $0 \leq r \leq at$，$0 \leq \rho \leq r$。等价于：在圆盘 $\rho \leq at$ 上，对每个点 $(\xi,\eta)$，$r$ 从 $\rho$ 到 $at$。

$$
\int_0^{at} \iint_{\rho\leq r} \cdots d\xi d\eta\,dr = \iint_{\rho\leq at} d\xi d\eta \int_{\rho}^{at} \cdots dr
$$

因此：

$$
\boxed{u(x,y,t) = \frac{1}{2\pi a^2} \iint_{\rho\leq at} \left[\int_{\rho}^{at} \frac{f(\xi,\eta, t-r/a)}{\sqrt{r^2-\rho^2}}\,dr\right] d\xi d\eta}
\tag{6.1''}
$$

**与三维推迟势的对比**：

| | 三维推迟势 | 二维非齐次解 (6.1'') |
|:---:|:---|:---|
| 空间积分区域 | 球体 $r \leq at$ | **圆盘** $\rho \leq at$ |
| 被积函数 | $\frac{f(\xi, t-r/a)}{r}$ | $\int_{\rho}^{at} \frac{f(\xi,\eta, t-r/a)}{\sqrt{r^2-\rho^2}}\,dr$ |
| 权重 | 简单的 $1/r$ | **积分核**（对 $r$ 积分）|

**关键差异**：三维推迟势中，点 $(\xi,\eta,\zeta)$ 对 $u(x,t)$ 的贡献只来自**唯一的**推迟时间 $t - r/a$（因为 $r$ 由空间位置确定）。但在二维中，圆盘上的点 $(\xi,\eta)$ 对应的"三维球面"被压扁成了圆环，**多个** $r$ 值（从 $\rho$ 到 $at$）都对同一 $(\xi,\eta)$ 有贡献——这正是二维有"后效"的数学根源。

#### 6.5.3 关于对数积分的详细计算

文档中曾出现的积分：

$$
I = \int_{-\sqrt{a^2t^2-\rho^2}}^{\sqrt{a^2t^2-\rho^2}}\frac{d\zeta}{\sqrt{\rho^2+\zeta^2}}
$$

虽然它在波动方程降维中**不能直接提出**，但积分本身是可以严格计算的。下面是详细步骤：

**换元**：令 $\zeta = \rho\tan\theta$，$d\zeta = \rho\sec^2\theta\,d\theta$

则 $\sqrt{\rho^2+\zeta^2} = \rho\sec\theta$，被积函数化为：

$$
\frac{d\zeta}{\sqrt{\rho^2+\zeta^2}} = \frac{\rho\sec^2\theta\,d\theta}{\rho\sec\theta} = \sec\theta\,d\theta
$$

**积分限转换**：
- 当 $\zeta = 0$ 时，$\theta = 0$
- 当 $\zeta = \sqrt{a^2t^2-\rho^2}$ 时，$\tan\theta = \frac{\sqrt{a^2t^2-\rho^2}}{\rho}$

由 $1+\tan^2\theta = \sec^2\theta$：

$$
\sec\theta = \sqrt{1+\frac{a^2t^2-\rho^2}{\rho^2}} = \frac{at}{\rho}
$$

所以上限对应的 $\theta = \arccos\frac{\rho}{at}$（或 $\arcsin\frac{\sqrt{a^2t^2-\rho^2}}{at}$）。

**计算定积分**：

$$
I = 2\int_0^{\arccos(\rho/at)} \sec\theta\,d\theta = 2\Big[\ln|\sec\theta+\tan\theta|\Big]_0^{\arccos(\rho/at)}
$$

在 $\theta=0$：$\sec 0 = 1$，$\tan 0 = 0$，所以 $\ln(1) = 0$。

在上限：$\sec\theta = \frac{at}{\rho}$，$\tan\theta = \frac{\sqrt{a^2t^2-\rho^2}}{\rho}$。

因此：

$$
\boxed{I = 2\ln\left(\frac{at+\sqrt{a^2t^2-\rho^2}}{\rho}\right)}
\tag{6.2}
$$

**这个积分在什么语境下出现？**

- **Laplace 方程（椭圆型）**：对数势 $-\frac{1}{2\pi}\ln\rho$ 是二维 Laplace 方程的基本解。三维基本解 $\frac{1}{4\pi r}$ 对 $z$ 的**无界**积分 $\int_{-\infty}^{+\infty} \frac{dz}{\sqrt{\rho^2+z^2}}$ 是**发散**的，因此二维对数势不是简单地从三维 Newton 势"积分降维"得到——需要正规化（减去无穷常数）。
- **波动方程（双曲型）**：积分 (6.2) 有**自然的截断** $|\zeta|\leq\sqrt{a^2t^2-\rho^2}$（来自球体 $r\leq at$ 的限制），因此收敛。但它并不直接给出波动方程的解，正确的二维非齐次波动方程解是公式 (6.1)。

#### 6.5.4 小结

| 方程 | 三维 | 二维 |
|:---:|:---|:---|
| **齐次波动方程** | Kirchhoff（球面积分） | Poisson（圆盘面积分） |
| **非齐次波动方程** | 推迟势（球体体积分） | 公式 (6.1)：圆盘面积分 + 时间积分 |
| **Laplace 方程** | $\frac{1}{4\pi r}$（Newton 势） | $-\frac{1}{2\pi}\ln\rho$（对数势） |

**核心教训**：降维法对非齐次方程仍然有效，但必须走**齐次化原理 $\to$ Kirchhoff 公式 $\to$ 球面积分投影**的路径。直接从推迟势对 $z$ 积分不可行，因为外力通过推迟时间间接依赖于 $z$。

---

## 7. 常见误区

> [!warning] 误区一：降维法是"从复杂到简单"
> 实际上，降维法的结果是二维公式 (4.40) 比三维 Kirchhoff 公式**更复杂**——它涉及圆盘上的面积分，且含有奇性因子。三维公式只涉及球面积分，被积函数光滑。

> [!warning] 误区二：惠更斯原理在"任何"三维问题中都成立
> 惠更斯原理严格成立的前提是**空间维数为奇数且 $\geq 3$**。对于非齐次方程（有持续外力作用），即使有后阵面，外力本身可能持续施加影响，因此"扰动立即停止"的说法只适用于齐次方程。

> [!warning] 误区三：降维法可以直接从高维公式"令 $z=0$"得到
> 不是简单地令 $z=0$。关键是**初始数据不依赖于 $z$**，这导致上下半球的积分可以叠加投影。如果初始数据依赖于 $z$，则上下半球的被积函数不同，无法简单叠加。

> [!warning] 误区四：二维 Poisson 公式中 $\frac{1}{\sqrt{a^2t^2-r^2}}$ 的奇性使得积分发散
> 在圆盘边界 $r=at$ 处，虽然被积函数趋于无穷，但积分 $\int_0^{at}\frac{rdr}{\sqrt{a^2t^2-r^2}}$ 是收敛的（令 $r = at\sin\theta$ 可验证）。因此二维 Poisson 公式对连续初值给出良定义的解。

---

## 8. 总结：降维法在整体框架中的位置

```
三维波动方程 (4.14)
        |
        v
    球平均 M_u
        |
        v
  Darboux 方程
        |
        v
  v = rM_u 降维
        |
        v
  一维波动方程 → d'Alembert 公式
        |
        v
  Kirchhoff 公式 (4.30) —— 球面积分
        |
        v
  Hadamard 降维法（初始数据与 z 无关）
        |
        v
  二维 Poisson 公式 (4.40) —— 圆盘面积分
```

降维法揭示了高维与低维波动方程之间的深刻联系：**低维解是高维解在特定对称性下的限制**。这种"嵌入-限制"的思想不仅适用于波动方程，也是偏微分方程理论中处理复杂问题的常用策略。

| | 三维 Kirchhoff | 二维 Poisson |
|:---:|:---|:---|
| **积分区域** | 球面 $S_{at}$（边界） | 圆盘 $\Sigma_{at}$（内部） |
| **被积函数** | 光滑 | 含边界奇性 $1/\sqrt{at-r}$ |
| **依赖区域** | 球面（$n-1$ 维） | 圆盘（$n$ 维） |
| **惠更斯原理** | 成立（严格前后阵面） | 不成立（有后效） |
| **衰减阶** | $t^{-1}$ | $t^{-1/2}$ |
