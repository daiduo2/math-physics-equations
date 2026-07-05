# 附录 — 球坐标下的 Laplacian 与径向 Darboux 算子

> [!motivation] 为什么要单独推导？
> 引理 4.1 的核心等式 (4.21)> $$\Delta M_u \;=\; \frac{\partial^2 M_u}{\partial r^2} + \frac{n-1}{r}\frac{\partial M_u}{\partial r}$$
> 表明：球平均 $M_u$ 的 $n$ 维 Laplacian 恰好等于一个仅含径向导数的算子作用在 $M_u$ 上。
>
> 这一结论在引理 4.1 的证明中是通过**散度定理 + 变量替换**得到的。但为什么这个等式成立？其深层原因是：**球平均消去了角度依赖性，只留下径向结构；而 Laplace 算子在球坐标下的径向部分正好就是 Darboux 算子**。
>
> 本附录从球坐标出发，给出这一联系的三种独立推导：正交坐标系法、度量张量法、散度法。

---

## 1. 正交曲线坐标系法（最直接）

### 1.1 一般公式

对于三维**正交曲线坐标系** $(q_1, q_2, q_3)$，若弧长元为

$$
dS^2 \;=\; h_1^2\,dq_1^2 \;+\; h_2^2\,dq_2^2 \;+\; h_3^2\,dq_3^2
$$

则 Laplace 算子为：

$$
\Delta f \;=\; \frac{1}{h_1 h_2 h_3}\left[
\frac{\partial}{\partial q_1}\!\left(\frac{h_2 h_3}{h_1}\frac{\partial f}{\partial q_1}\right)
\;+\; \frac{\partial}{\partial q_2}\!\left(\frac{h_1 h_3}{h_2}\frac{\partial f}{\partial q_2}\right)
\;+\; \frac{\partial}{\partial q_3}\!\left(\frac{h_1 h_2}{h_3}\frac{\partial f}{\partial q_3}\right)
\right] \tag{A.1}
$$

这是正交坐标系下 Laplacian 的标准表达式，可由度量张量的行列式直接读出。

### 1.2 球坐标系的设定

三维球坐标 $(r, \theta, \varphi)$：

$$
\begin{cases}
x \;=\; r\sin\theta\cos\varphi \\[4pt]
y \;=\; r\sin\theta\sin\varphi \\[4pt]
z \;=\; r\cos\theta
\end{cases}
$$

其中：
- $r \geq 0$：径向距离
- $\theta \in [0, \pi]$：极角（与 $z$ 轴的夹角）
- $\varphi \in [0, 2\pi)$：方位角

### 1.3 计算 Lamé 系数（尺度因子）

尺度因子定义为 $h_i = \left|\dfrac{\partial \mathbf{r}}{\partial q_i}\right|$：

**$h_r$：**

$$
\frac{\partial \mathbf{r}}{\partial r}
\;=\; (\sin\theta\cos\varphi,\; \sin\theta\sin\varphi,\; \cos\theta)
$$

$$h_r \;=\; \left|\frac{\partial \mathbf{r}}{\partial r}\right|
\;=\; \sqrt{\sin^2\theta\cos^2\varphi + \sin^2\theta\sin^2\varphi + \cos^2\theta}
\;=\; 1
$$

**$h_\theta$：**

$$
\frac{\partial \mathbf{r}}{\partial \theta}
\;=\; (r\cos\theta\cos\varphi,\; r\cos\theta\sin\varphi,\; -r\sin\theta)
$$

$$h_\theta
\;=\; r\sqrt{\cos^2\theta\cos^2\varphi + \cos^2\theta\sin^2\varphi + \sin^2\theta}
\;=\; r\sqrt{\cos^2\theta + \sin^2\theta}
\;=\; r
$$

**$h_\varphi$：**

$$
\frac{\partial \mathbf{r}}{\partial \varphi}
\;=\; (-r\sin\theta\sin\varphi,\; r\sin\theta\cos\varphi,\; 0)
$$

$$h_\varphi
\;=\; r\sin\theta\sqrt{\sin^2\varphi + \cos^2\varphi}
\;=\; r\sin\theta
$$

**总结：**

$$
h_r = 1, \qquad h_\theta = r, \qquad h_\varphi = r\sin\theta
$$

### 1.4 代入一般公式

$$h_1 h_2 h_3 \;=\; 1 \cdot r \cdot r\sin\theta \;=\; r^2\sin\theta$$

代入 (A.1)：

$$
\Delta f
\;=\; \frac{1}{r^2\sin\theta}\left[
\frac{\partial}{\partial r}\!\left(\frac{r \cdot r\sin\theta}{1}\frac{\partial f}{\partial r}\right)
\;+\; \frac{\partial}{\partial \theta}\!\left(\frac{1 \cdot r\sin\theta}{r}\frac{\partial f}{\partial \theta}\right)
\;+\; \frac{\partial}{\partial \varphi}\!\left(\frac{1 \cdot r}{r\sin\theta}\frac{\partial f}{\partial \varphi}\right)
\right]
$$

化简各项：

$$
\Delta f
\;=\; \frac{1}{r^2\sin\theta}\left[
\frac{\partial}{\partial r}\!\left(r^2\sin\theta\,\frac{\partial f}{\partial r}\right)
\;+\; \frac{\partial}{\partial \theta}\!\left(\sin\theta\,\frac{\partial f}{\partial \theta}\right)
\;+\; \frac{\partial}{\partial \varphi}\!\left(\frac{1}{\sin\theta}\frac{\partial f}{\partial \varphi}\right)
\right]
$$

由于 $\sin\theta$ 不依赖于 $r$，第一项中的 $\sin\theta$ 可提出：

$$
\boxed{\Delta f
\;=\; \underbrace{\frac{1}{r^2}\frac{\partial}{\partial r}\!\left(r^2\frac{\partial f}{\partial r}\right)}_{\text{径向部分}}
\;+\; \underbrace{\frac{1}{r^2\sin\theta}\frac{\partial}{\partial \theta}\!\left(\sin\theta\,\frac{\partial f}{\partial \theta}\right)
\;+\; \frac{1}{r^2\sin^2\theta}\frac{\partial^2 f}{\partial \varphi^2}}_{\text{角度部分（球面 Laplacian）}}
} \tag{A.2}
$$

---

### 1.5 提取径向部分

若 $f$ 是**径向函数**，即 $f(x) = w(r)$ 仅依赖于 $r = |x|$，则角度导数为零，(A.2) 只剩下：

$$
\Delta w(r)
\;=\; \frac{1}{r^2}\frac{d}{dr}\!\left(r^2\frac{dw}{dr}\right)
\;=\; \frac{1}{r^2}\left(2r\frac{dw}{dr} + r^2\frac{d^2w}{dr^2}\right)
$$

$$
\boxed{\Delta w(r) \;=\; \frac{d^2w}{dr^2} + \frac{2}{r}\frac{dw}{dr}} \tag{A.3}
$$

这正是 **$n=3$ 时的 Darboux 算子**！

---

## 2. 度量张量法（最几何）

### 2.1 球坐标下的度量张量

由弧长元：

$$
dS^2 \;=\; dr^2 \;+\; r^2\,d\theta^2 \;+\; r^2\sin^2\theta\,d\varphi^2
$$

度量张量 $g_{ij}$ 为对角矩阵：

$$
g_{ij} \;=\; \mathrm{diag}(1,\; r^2,\; r^2\sin^2\theta)
$$

逆度量：

$$
g^{ij} \;=\; \mathrm{diag}\!\left(1,\; \frac{1}{r^2},\; \frac{1}{r^2\sin^2\theta}\right)
$$

行列式：

$$
g \;=\; \det(g_{ij}) \;=\; r^4\sin^2\theta
$$

### 2.2 Laplace-Beltrami 公式

在任意 Riemann 流形上，Laplace 算子（Laplace-Beltrami 算子）为：

$$
\Delta f
\;=\; \frac{1}{\sqrt{g}}\frac{\partial}{\partial q_i}\!\left(\sqrt{g}\,g^{ij}\frac{\partial f}{\partial q_j}\right)
$$

（Einstein 求和约定）

代入球坐标：

$$
\Delta f
\;=\; \frac{1}{r^2\sin\theta}\left[
\frac{\partial}{\partial r}\!\left(r^2\sin\theta \cdot 1 \cdot \frac{\partial f}{\partial r}\right)
\;+\; \frac{\partial}{\partial \theta}\!\left(r^2\sin\theta \cdot \frac{1}{r^2} \cdot \frac{\partial f}{\partial \theta}\right)
\;+\; \frac{\partial}{\partial \varphi}\!\left(r^2\sin\theta \cdot \frac{1}{r^2\sin^2\theta} \cdot \frac{\partial f}{\partial \varphi}\right)
\right]
$$

化简后与 (A.2) 完全一致。

### 2.3 几何意义

- **径向部分** $\dfrac{1}{r^2}\partial_r(r^2\partial_r)$ 来源于面积元的径向膨胀：球面面积 $4\pi r^2$ 随 $r$ 增大
- **角度部分**（球面 Laplacian $\Delta_{S^2}$）描述函数在球面上的变化
- 整体结构：$\Delta = \partial_r^2 + \dfrac{2}{r}\partial_r + \dfrac{1}{r^2}\Delta_{S^2}$

---

## 3. 散度-梯度法（最物理）

### 3.1 基本恒等式

Laplacian 是梯度的散度：$\Delta f = \nabla\cdot(\nabla f)$

在球坐标下：
- 梯度：$\nabla f = \dfrac{\partial f}{\partial r}\mathbf{e}_r + \dfrac{1}{r}\dfrac{\partial f}{\partial \theta}\mathbf{e}_\theta + \dfrac{1}{r\sin\theta}\dfrac{\partial f}{\partial \varphi}\mathbf{e}_\varphi$
- 散度：$\nabla\cdot\mathbf{A} = \dfrac{1}{r^2\sin\theta}\left[\dfrac{\partial}{\partial r}(r^2\sin\theta\,A_r) + \cdots\right]$

直接计算 $\nabla\cdot(\nabla f)$ 同样得到 (A.2)。

### 3.2 径向函数的简化

对径向函数 $w(r)$：
- 梯度：$\nabla w = w'(r)\,\mathbf{e}_r$（只有径向分量）
- 散度：$\nabla\cdot(w'\mathbf{e}_r) = \dfrac{1}{r^2}\dfrac{d}{dr}(r^2 w') = w'' + \dfrac{2}{r}w'$

再次得到 (A.3)。

---

## 4. $n$ 维推广

### 4.1 $n$ 维球坐标

$n$ 维空间中，球坐标为 $(r, \theta_1, \theta_2, \dots, \theta_{n-1})$，其中：
- $r \geq 0$：径向距离
- $\theta_1, \dots, \theta_{n-2} \in [0, \pi]$：极角
- $\theta_{n-1} \in [0, 2\pi)$：方位角

### 4.2 $n$ 维 Laplacian 的径向部分

$n$ 维 Laplacian 在球坐标下的径向部分为：

$$
\Delta^{\text{(radial)}}_n
\;=\; \frac{1}{r^{n-1}}\frac{\partial}{\partial r}\!\left(r^{n-1}\frac{\partial}{\partial r}\right)
\;=\; \frac{\partial^2}{\partial r^2} + \frac{n-1}{r}\frac{\partial}{\partial r}
$$

**验证展开：**

$$
\frac{1}{r^{n-1}}\frac{\partial}{\partial r}\!\left(r^{n-1}\frac{\partial f}{\partial r}\right)
\;=\; \frac{1}{r^{n-1}}\left[(n-1)r^{n-2}\frac{\partial f}{\partial r} + r^{n-1}\frac{\partial^2 f}{\partial r^2}\right]
$$

$$
\;=\; \frac{n-1}{r}\frac{\partial f}{\partial r} + \frac{\partial^2 f}{\partial r^2}
$$

这正是 **$n$ 维 Darboux 算子**。

### 4.3 维度对照表

| 维度 | 径向 Laplacian | 面积/体积元 | Darboux 算子 |
|:---:|:---|:---|:---|
| $n=1$ | $\partial_r^2$ | — | $\partial_r^2$ |
| $n=2$ | $\dfrac{1}{r}\partial_r(r\partial_r)$ | $2\pi r$ | $\partial_r^2 + \dfrac{1}{r}\partial_r$ |
| $n=3$ | $\dfrac{1}{r^2}\partial_r(r^2\partial_r)$ | $4\pi r^2$ | $\partial_r^2 + \dfrac{2}{r}\partial_r$ |
| $n$ | $\dfrac{1}{r^{n-1}}\partial_r(r^{n-1}\partial_r)$ | $\omega_{n-1}r^{n-1}$ | $\partial_r^2 + \dfrac{n-1}{r}\partial_r$ |

---

## 5. 与引理 4.1 的联系

### 5.1 为什么球平均只留下径向部分？

引理 4.1 的核心观察是：

> **$M_u(x,r,t)$ 作为 $r$ 的函数，已经"平均掉"了所有角度信息。**

具体来说：
- $M_u$ 的定义是对单位球面 $S^{n-1}$ 上的角度变量做平均
- Laplace 算子 $\Delta$ 作用于 $M_u$ 时，角度部分作用在角度平均后的函数上
- 但球平均 $M_u$ 不依赖于方向 $\omega$，只依赖于 $r$

因此 $\Delta_{S^{n-1}} M_u = 0$，只剩下径向部分：

$$
\Delta M_u
\;=\; \left(\frac{\partial^2}{\partial r^2} + \frac{n-1}{r}\frac{\partial}{\partial r}\right)M_u
\;+\; \frac{1}{r^2}\underbrace{\Delta_{S^{n-1}}M_u}_{=\,0}
$$

这就是引理 4.1 中等式 (4.21) 的几何本质。

### 5.2 两种推导的对比

| 方法 | 引理 4.1 的证明 | 本附录的球坐标推导 |
|:---|:---|:---|
| **出发点** | $M_u$ 的定义 + 散度定理 | Laplacian 的坐标表达式 |
| **核心操作** | 曲面积分 $\to$ 体积分 $\to$ 再求导 | 直接计算坐标变换 |
| **优势** | 不依赖具体维度公式，更具一般性 | 几何直观，明确看到角度/径向分离 |
| **揭示的本质** | 球平均的"降维"效应 | Laplacian 的径向-角度分解 |

**两种方法殊途同归**，都证明了同一个等式：

$$
\boxed{\Delta M_u \;=\; \frac{\partial^2 M_u}{\partial r^2} + \frac{n-1}{r}\frac{\partial M_u}{\partial r}}
$$

---

## 6. 补充：从守恒形式看 Darboux 算子

### 6.1 通量解释

将径向 Laplacian 写成守恒形式：

$$
\Delta^{\text{(radial)}}_n f
\;=\; \frac{1}{r^{n-1}}\frac{\partial}{\partial r}\!\left(r^{n-1}\frac{\partial f}{\partial r}\right)
$$

乘以 $r^{n-1}$：

$$
r^{n-1}\Delta^{\text{(radial)}}_n f
\;=\; \frac{\partial}{\partial r}\!\left(r^{n-1}\frac{\partial f}{\partial r}\right)
$$

这恰好是**径向热流（或波的能量流）的守恒形式**：
- $r^{n-1}$：球面面积因子（$n-1$ 维球面的面积正比于 $r^{n-1}$）
- $\partial_r f$：径向梯度（"驱动力"）
- $r^{n-1}\partial_r f$：通过半径 $r$ 球面的总通量

### 6.2 与引理 4.1 中 (*) 式的联系

回顾引理 4.1 证明中的 (*) 式：

$$
\frac{\partial M_u}{\partial r}
\;=\; \frac{1}{\omega_{n-1}r^{n-1}}\int_{|y-x|\leq r}\Delta u(y,t)\,dy
$$

右端的分母 $\omega_{n-1}r^{n-1}$ 正是半径 $r$ 的 $n-1$ 维球面的面积。这解释了为什么 Darboux 算子中出现 $r^{n-1}$ 因子——它来源于球面面积的几何缩放。

---

## 7. 总结

$$
\boxed{\text{球坐标下的 Laplacian}
\;=\; \underbrace{\frac{\partial^2}{\partial r^2} + \frac{n-1}{r}\frac{\partial}{\partial r}}_{\text{Darboux 算子}}
\;+\; \underbrace{\frac{1}{r^2}\Delta_{S^{n-1}}}_{\text{角度部分}}
}
$$

对**径向函数**或**球平均**（角度已被平均掉），角度部分为零，只剩下 Darboux 算子。这就是引理 4.1 中等式 (4.21) 的几何根源。

| 维度 | 关键公式 | 物理意义 |
|:---:|:---|:---|
| $n=1$ | $\partial_r^2$ | 无曲率，平直空间 |
| $n=2$ | $\partial_r^2 + \frac{1}{r}\partial_r$ | 圆周长度 $2\pi r$ 的效应 |
| $n=3$ | $\partial_r^2 + \frac{2}{r}\partial_r$ | 球面面积 $4\pi r^2$ 的效应 |
| 一般 $n$ | $\partial_r^2 + \frac{n-1}{r}\partial_r$ | $n-1$ 维球面面积 $\omega_{n-1}r^{n-1}$ 的效应 |

系数 $\dfrac{n-1}{r}$ 的物理本质是**几何曲率**：维度越高，球面"膨胀"越快，径向导数的"稀释"效应越强。
