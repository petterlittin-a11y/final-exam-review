# 03 — 熵、互信息量与 Markov 信源

> **覆盖复习题**：6（三进制一阶Markov信源熵）、10（二阶Markov信源熵）、18（高斯信道差熵互信息）

---

## 📋 公式与定理速查（第一页）

### 1. 离散熵基本公式
$$H(X) = -\sum_{x} p(x)\log p(x)$$
$$H(X,Y) = H(X) + H(Y|X) \quad \text{(链式法则)}$$
$$I(X;Y) = H(Y) - H(Y|X) = H(X) - H(X|Y)$$

### 2. 高斯分布差熵公式
对 $X \sim \mathcal{N}(\mu, \sigma^2)$，$p(x)=\frac{1}{\sqrt{2\pi\sigma^2}}e^{-\frac{(x-\mu)^2}{2\sigma^2}}$：
$$h(X) = \frac{1}{2}\log(2\pi e \sigma^2)$$

对联合高斯向量 $\mathbf{Z} \sim \mathcal{N}(\boldsymbol{\mu}, \mathbf{K})$（$n$维）：
$$h(\mathbf{Z}) = \frac{1}{2}\log\big((2\pi e)^n |\mathbf{K}|\big)$$

### 3. 高斯分布统计积分
$$\int_{-\infty}^{\infty} e^{-ax^2} dx = \sqrt{\frac{\pi}{a}} \qquad (a>0)$$
$$\int_{-\infty}^{\infty} x^2 e^{-ax^2} dx = \frac{1}{2a}\sqrt{\frac{\pi}{a}} \qquad (a>0)$$

**方差识别**：$p(x) = \frac{1}{\sqrt{2\pi\sigma^2}} e^{-\frac{x^2}{2\sigma^2}}$，方差 = $\sigma^2$

**考试常用参数映射**：$p(x) = \frac{1}{\sqrt{A\pi}} e^{-Bx^2}$，则 $\sigma^2 = \frac{1}{2B}$，归一化要求 $A = 2/B$

### 4. Markov信源熵率
**平稳一阶Markov**：$H_{\infty} = H(X_2|X_1) = -\sum_{i,j} w_i P_{ij} \log P_{ij}$（$w_i$为稳态分布）

**一般平稳$k$阶Markov**：$H_{\infty} = H(X_{k+1}|X_k,\dots,X_1)$

**N次扩展平均熵率**：$H_N = \frac{1}{N}H(X_1\cdots X_N)$，$H_N \searrow H_{\infty}$

### 5. 链式法则展开模板
$$\begin{aligned}
H(X_1 X_2 \cdots X_n) &= H(X_1) + H(X_2|X_1) + H(X_3|X_1 X_2) + \cdots + H(X_n|X_1\cdots X_{n-1}) \\
&= H(X_1) + \sum_{k=2}^{n} H(X_k|X_{k-1},\dots,X_1)
\end{aligned}$$

### 6. 互信息等价表达式
$$\begin{aligned}
I(X;Y) &= H(Y) - H(Y|X) = H(X) - H(X|Y) \\
&= H(X) + H(Y) - H(X,Y) \\
&= D(p(x,y) \| p(x)p(y))
\end{aligned}$$

---

## 知识点整理

### 1. 离散熵与链式法则
- 熵是信源平均不确定度的度量，也是无失真压缩的理论下界
- 链式法则：$H(X_1,\dots,X_n) = \sum_{k=1}^n H(X_k|X_{k-1},\dots,X_1)$
- 条件减少熵：$H(X|Y) \le H(X)$，等号当且仅当 $X\perp Y$

### 2. 互信息量
- $I(X;Y)$ = 已知 $Y$ 后消除的关于 $X$ 的不确定度
- 非负性：$I(X;Y) \ge 0$（由KL散度非负性）
- 关于 $P(x)$ 凹（固定信道），关于 $P(y|x)$ 凸（固定输入分布）
- 数据处理不等式：$X\to Y\to Z$ ⇒ $I(X;Y) \ge I(X;Z)$

### 3. 连续随机变量差熵
- 差熵 $h(X) = -\int p(x)\log p(x)dx$ 没有绝对的非负性
- 给定方差约束下，高斯分布差熵最大：$h(X) \le \tfrac{1}{2}\log(2\pi e\sigma^2)$
- 给定区间约束下，均匀分布差熵最大
- 连续互信息：$I(X;Y) = h(Y) - h(Y|X)$，非负性保持

### 4. Markov信源熵率计算
- **一阶Markov**：$H(X_1X_2X_3) = H(X_1) + H(X_2|X_1) + H(X_3|X_2)$
  - 平稳时：$H(X_3|X_2) = H(X_2|X_1)$，故 $= H(X_1) + 2H(X_2|X_1)$
- **二阶Markov**：$H(X_1\cdots X_n) = H(X_1) + H(X_2|X_1) + (n-2)H(X_3|X_1X_2)$
- **极限熵** = 条件熵的极限：$H_{\infty} = H(X_{k+1}|X_k,\dots,X_1)$

---

### 5. 碰撞概率下界（Rényi熵与Shannon熵关系）

**命题**：若 $X$ 与 $X'$ 独立同分布 (i.i.d.)，具有熵 $H(X)$，则：
$$\Pr(X=X') \ge 2^{-H(X)}$$

**证明**（Jensen不等式）：
$$\begin{aligned}
H(X) &= \mathbb{E}[-\log p(X)] \ge -\log \mathbb{E}[p(X)] \quad (\text{Jensen: }f(y)=-\log y \text{ 凸})\\
\mathbb{E}[p(X)] &= \sum_x p(x) \cdot p(x) = \sum_x p(x)^2 = \Pr(X=X')
\end{aligned}$$
故 $H(X) \ge -\log \Pr(X=X')$ ⇒ $\Pr(X=X') \ge 2^{-H(X)}$。等号当且仅当 $p(x)$ 均匀分布。

**含义**：Shannon熵越大，碰撞概率越小；碰撞概率下界由熵唯一确定。

---

### 6. 相对熵（KL 散度）的非负性与互信息非负性

**命题**：$D(p\|q) = \sum_x p(x)\log\frac{p(x)}{q(x)} \ge 0$，等号当且仅当 $p=q$ 处处成立。

**证明**：利用 $\log t \le (t-1)\log e$（等号当 $t=1$）：
$$\begin{aligned}
-D(p\|q) &= \sum_{x: p(x)>0} p(x)\log\frac{q(x)}{p(x)} \le \sum_x p(x)\left(\frac{q(x)}{p(x)}-1\right)\log e \\
&= \big(\sum_x q(x) - \sum_x p(x)\big)\log e \le (1-1)\log e = 0
\end{aligned}$$

**推论 — 互信息非负性**：$I(X;Y) = D(p(x,y)\|p(x)p(y)) \ge 0$。

**Log-Sum 不等式（对数不等式）**：

对任意两组非负序列 $\{a_i\}_{i=1}^n$, $\{b_i\}_{i=1}^n$（约定 $0\log \frac{0}{0}=0$, $a\log\frac{a}{0}=\infty$ 若 $a>0$）：
$$\sum_{i=1}^n a_i \log\frac{a_i}{b_i} \ge \left(\sum_{i=1}^n a_i\right) \log\frac{\sum_i a_i}{\sum_i b_i}$$

**直观**：求和号在对数"外面"比在"里面"更小——加权对数比的和 ≥ 总和的加权对数比。这是 KL 散度凸性的核心工具，也是证明**熵的凹性**、**互信息凸性**、**率失真函数凸性**的万能钥匙。

**相对熵的凸性（由 Log-Sum 不等式推出）**：
$$D(\lambda p_1 + (1-\lambda)p_2 \| \lambda q_1 + (1-\lambda)q_2) \le \lambda D(p_1\|q_1) + (1-\lambda)D(p_2\|q_2)$$

**Gibbs 不等式（吉布斯不等式）**：

对任意两个概率分布 $P=\{p_i\}$ 和 $Q=\{q_i\}$（$\sum p_i = \sum q_i = 1$）：
$$-\sum_i p_i \log p_i \le -\sum_i p_i \log q_i \qquad \text{即} \qquad H(P) \le -\sum_i p_i \log q_i$$

**等价含义**：用 $Q$ 的码长 $\ell_i = -\log q_i$ 去编码真实分布 $P$ 的信源，平均码长 $\ge$ 信源熵 $H(P)$——任何"用错码本"都会带来码率损失。

**证明**：Gibbs 不等式就是 $D(p\|q) \ge 0$ 的等价变形：
$$\begin{aligned}
D(p\|q) = \sum_i p_i \log\frac{p_i}{q_i} \ge 0
&\Longrightarrow \sum_i p_i \log p_i - \sum_i p_i \log q_i \ge 0 \\
&\Longrightarrow H(P) \le -\sum_i p_i \log q_i
\end{aligned}$$

等号当且仅当 $p_i = q_i$ 对所有 $i$ 成立。

**Gibbs 不等式的考试应用场景**：
- 证明 Huffman 码的码长下界：$\bar{L} \ge H(X)$（取 $q_i = 2^{-\ell_i}$，利用 Kraft 不等式可得 $H(P) \le \bar{L}$）
- 证明最优码长满足 $\ell_i = \lceil -\log p_i \rceil$ 时平均码长 $< H(X) + 1$
- 证明离散最大熵定理：$H(P) \le \log|\mathcal{X}|$（取 $q_i = 1/|\mathcal{X}|$）

### 6b. 相对熵的多元展开 — 考试证明题

**命题（三元相对熵的熵和分解）**：证明
$$D\big(p(x,y,z) \,\big\|\, p(x)p(y)p(z)\big) = H(X) + H(Y) + H(Z) - H(X,Y,Z)$$
并给出该相对熵为零的条件。

**证明**：

由相对熵（KL散度）的定义展开：
$$\begin{aligned}
D\big(p(x,y,z) \,\big\|\, p(x)p(y)p(z)\big)
&= \sum_{x,y,z} p(x,y,z) \log\frac{p(x,y,z)}{p(x)p(y)p(z)} \\
&= \sum_{x,y,z} p(x,y,z) \big[\log p(x,y,z) - \log p(x) - \log p(y) - \log p(z)\big] \\
&= \underbrace{\sum_{x,y,z} p(x,y,z) \log p(x,y,z)}_{=-H(X,Y,Z)} - \sum_{x,y,z} p(x,y,z)\log p(x) - \cdots
\end{aligned}$$

对第二项利用边缘化 $\sum_{y,z} p(x,y,z) = p(x)$：
$$\sum_{x,y,z} p(x,y,z)\log p(x) = \sum_x p(x)\log p(x) = -H(X)$$

同理第三项得 $-H(Y)$，第四项得 $-H(Z)$。全部代入：
$$\begin{aligned}
D\big(p(x,y,z) \,\big\|\, p(x)p(y)p(z)\big)
&= (-H(X,Y,Z)) - (-H(X)) - (-H(Y)) - (-H(Z)) \\
&= H(X) + H(Y) + H(Z) - H(X,Y,Z)
\end{aligned}$$
证毕。$\blacksquare$

**相对熵为零的条件**：

由 KL 散度的性质，$D(p\|q) = 0$ 当且仅当 $p = q$ 几乎处处成立。此处：
$$p(x,y,z) = p(x)p(y)p(z) \quad \forall x,y,z$$

即 $X, Y, Z$ **三者相互独立**。

此时 $H(X,Y,Z) = H(X) + H(Y) + H(Z)$，代入命题中的等式，右端 = 0。

**引申 — 二元情形的对照**：
$$D\big(p(x,y) \,\big\|\, p(x)p(y)\big) = H(X) + H(Y) - H(X,Y) = I(X;Y)$$

三元情形本质上就是三变量互信息 $I(X;Y;Z)$ 的 KL 散度表示，但通常不直接称为"三变量互信息"（因为互信息的多元推广有多种等价定义）。最稳妥的表述就是本题的"熵的和分解"形式。

**考试答题模板**：
1. 写出 KL 散度定义式
2. 将对数展开为 $\log p(x,y,z) - \log p(x) - \log p(y) - \log p(z)$
3. 逐项边缘化归约到 $H(X), H(Y), H(Z)$ 和 $H(X,Y,Z)$
4. 代数合并得结论
5. 等号条件：$X, Y, Z$ 相互独立

---

### 7. 互信息的双凸性（考试常用结论）

- **固定信道 $P(y|x)$**：$I(X;Y)$ 关于输入分布 $P(x)$ 是**凹函数** → 容量 $C = \max_{P(x)} I(X;Y)$ 是凸优化问题
- **固定输入分布 $P(x)$**：$I(X;Y)$ 关于信道转移 $P(y|x)$ 是**凸函数** → 率失真 $R(D) = \min I(X;\hat{X})$ 是凸优化问题

**互信息等价表达式速查**：
$$\begin{aligned}
I(X;Y) &= H(X) - H(X|Y) = H(Y) - H(Y|X) \\
&= H(X) + H(Y) - H(X,Y) \\
&= D(p(x,y) \| p(x)p(y)) = \mathbb{E}_{p(x,y)}\!\left[\log\frac{p(x,y)}{p(x)p(y)}\right]
\end{aligned}$$

---

### 8. 费诺不等式（完整证明）

**命题**：若 $X\to Y\to\hat{X}$ 为马尔可夫链，$P_e=\Pr(\hat{X}\neq X)$，则：
$$H(X|Y) \le H(X|\hat{X}) \le H(P_e) + P_e\log(|\mathcal{X}|-1)$$

**证明**：

定义误差指示变量 $E = \mathbf{1}\{X\neq\hat{X}\}$，$\Pr(E=1)=P_e$。

展开 $H(E, X|\hat{X})$ 的两种方式：

**方式一**：$H(E,X|\hat{X}) = H(X|\hat{X}) + \underbrace{H(E|X,\hat{X})}_{=0} = H(X|\hat{X})$

**方式二**：$H(E,X|\hat{X}) = H(E|\hat{X}) + H(X|E,\hat{X}) \le H(P_e) + H(X|E,\hat{X})$

其中 $H(X|E,\hat{X}) = \Pr(E=0)\underbrace{H(X|E=0,\hat{X})}_{=0} + \Pr(E=1)H(X|E=1,\hat{X}) \le P_e\log(|\mathcal{X}|-1)$

（因为 $E=0$ 时 $X=\hat{X}$ 确定；$E=1$ 时 $X$ 在 $|\mathcal{X}|-1$ 个值中，由最大熵定理 ≤ $\log(|\mathcal{X}|-1)$）

综合：$H(X|\hat{X}) \le H(P_e) + P_e\log(|\mathcal{X}|-1)$。再由 DPI：$H(X|Y) \le H(X|\hat{X})$。证毕。

---

### 9. 最大微分熵定理（完整证明）

**命题1（给定区间）**：在 $[a,b]$ 上，均匀分布微分熵最大：$h(X) \le \log(b-a)$。

**证明**：令 $g$ 为 $[a,b]$ 上的均匀分布，$f$ 为任意密度。由 $D(f\|g) \ge 0$：
$$0 \le D(f\|g) = -h(f) - \int f\log g = -h(f) + \log(b-a) \Rightarrow h(f) \le \log(b-a)$$

**命题2（给定方差）**：在 $\operatorname{Var}(X)=\sigma^2$ 约束下，高斯分布 $\mathcal{N}(\mu,\sigma^2)$ 微分熵最大：
$$h(X) \le \frac{1}{2}\log(2\pi e \sigma^2)$$

**证明**：令 $g\sim\mathcal{N}(\mu,\sigma^2)$，$f$ 为任意同方差密度。由 $D(f\|g) \ge 0$：
$$\begin{aligned}
-\int f\log g &= -\int f\left[-\frac{1}{2}\log(2\pi\sigma^2) - \frac{(x-\mu)^2}{2\sigma^2}\log e\right]dx \\
&= \frac{1}{2}\log(2\pi\sigma^2) + \frac{\log e}{2\sigma^2}\underbrace{\int f(x)(x-\mu)^2dx}_{=\sigma^2} \\
&= \frac{1}{2}\log(2\pi e\sigma^2) = h(g)
\end{aligned}$$
故 $D(f\|g) = h(g) - h(f) \ge 0 \Rightarrow h(f) \le h(g)$。证毕。

---

### 10. 联合高斯分布互信息（相关系数 $\rho$）

**命题**：设 $(X,Y)$ 为联合高斯，$\operatorname{Var}(X)=\sigma_X^2$, $\operatorname{Var}(Y)=\sigma_Y^2$, 相关系数 $\rho$。则：
$$I(X;Y) = -\frac{1}{2}\log(1-\rho^2)$$

**证明**：二元联合高斯协方差矩阵 $\mathbf{K} = \begin{bmatrix}\sigma_X^2 & \rho\sigma_X\sigma_Y \\ \rho\sigma_X\sigma_Y & \sigma_Y^2\end{bmatrix}$，行列式 $|\mathbf{K}| = \sigma_X^2\sigma_Y^2(1-\rho^2)$。
$$\begin{aligned}
h(X,Y) &= \frac{1}{2}\log\big((2\pi e)^2|\mathbf{K}|\big) = h(X) + h(Y) + \frac{1}{2}\log(1-\rho^2) \\
I(X;Y) &= h(X) + h(Y) - h(X,Y) = -\frac{1}{2}\log(1-\rho^2)
\end{aligned}$$

**特殊情况**：$\rho=0$ → $I=0$（独立）；$\rho\to\pm1$ → $I\to\infty$（完全线性相关）。

---

## 复习题详解

### 复习题6：三进制一阶Markov信源熵计算

**题目**：已知三进制一阶Markov信源 $P(X_1)=[0.4,0.3,0.3]$，条件概率矩阵：
$$P(X_2|X_1)=\begin{bmatrix}0.3&0.35&0.35\\0.45&0.2&0.35\\0.45&0.35&0.2\end{bmatrix}$$
1. 求 $H(X_1X_2X_3)$ 和熵率 $H_3$；2. 求极限熵 $H_{\infty}$。

**预备公式**：
- 链式法则：$H(X_1X_2X_3) = H(X_1) + H(X_2|X_1) + H(X_3|X_2)$
- 平稳一阶Markov：$H(X_3|X_2) = H(X_2|X_1)$
- 条件熵：$H(X_2|X_1) = \sum_{i} p(x_{1i}) \cdot H(\text{第}i\text{行})$
- 熵率：$H_3 = \frac{1}{3}H(X_1X_2X_3)$
- 极限熵：$H_{\infty} = H(X_2|X_1)$

**完整解答**：

**(a) 计算 $H(X_1)$：**
$$H(X_1) = -0.4\log0.4 - 0.3\log0.3 - 0.3\log0.3 = -(0.4\log0.4 + 2\times 0.3\log0.3)$$

**(b) 计算 $H(X_2|X_1)$：**
对每一行计算熵，然后加权：

- 第1行 $(0.3, 0.35, 0.35)$：$H_1 = -0.3\log0.3 - 2\times 0.35\log0.35$
- 第2行 $(0.45, 0.2, 0.35)$：$H_2 = -0.45\log0.45 - 0.2\log0.2 - 0.35\log0.35$
- 第3行 $(0.45, 0.35, 0.2)$：$H_3 = H_2$（对称）

$$H(X_2|X_1) = 0.4H_1 + 0.3H_2 + 0.3H_3 = 0.4H_1 + 2\times 0.3H_2$$

（数值结果：$H(X_2|X_1) = 1.541$ bit）

**(c) 计算 $H(X_1X_2X_3)$：**
$$\begin{aligned}
H(X_1X_2X_3) &= H(X_1) + H(X_2|X_1) + H(X_3|X_2) \\
&= H(X_1) + 2H(X_2|X_1) \quad (\because \text{平稳Markov}) \\
&= 1.571 + 2\times 1.541 = 4.653 \text{ bit}
\end{aligned}$$

**(d) 熵率与极限熵：**
$$H_3 = \frac{1}{3}H(X_1X_2X_3) = \frac{4.653}{3} = 1.551 \text{ bit}$$
$$H_{\infty} = H(X_2|X_1) = 1.541 \text{ bit}$$

**解法要点**：平稳Markov一阶信源的"去头公式"——$H(X_1\cdots X_n) = H(X_1) + (n-1)H(X_2|X_1)$，这是考试最常见形式。

---

### 复习题10：二阶Markov信源熵

**题目**：二进制二阶Markov信源：$P(X_1)=[0.5,0.5]$，一阶转移矩阵 $\begin{bmatrix}0.75&0.25\\0.25&0.75\end{bmatrix}$，二阶条件概率：
$$P(X_3|X_1X_2)=\begin{bmatrix}0.9&0.1\\0.7&0.3\\0.3&0.7\\0.1&0.9\end{bmatrix}$$
1. 求 $H(X_1\cdots X_n)$ 和 $H_n$；2. 求 $H_{\infty}$。

**预备公式**：
- 二阶Markov链式展开：$H(X_1\cdots X_n) = H(X_1) + H(X_2|X_1) + (n-2)H(X_3|X_1X_2)$
- 一阶条件熵加权：$H(X_2|X_1) = \sum_i p(x_{1i}) \cdot H(\text{第}i\text{行}) = 2\times 0.5\cdot H(0.75,0.25)$
- 二阶条件熵加权：需先求联合概率 $p(x_1,x_2) = p(x_1)p(x_2|x_1)$，再加权

**完整解答**：

**(a) 计算各条件熵：**

$$H(X_1) = -2\times 0.5\log0.5 = 1 \text{ bit}$$

$$H(X_2|X_1) = 2\times 0.5 \cdot H(0.75, 0.25) = H(0.75, 0.25) = 0.811 \text{ bit}$$

二阶条件概率矩阵的4行分别对应 $(x_1,x_2) = (0,0), (0,1), (1,0), (1,1)$。

先求联合概率：
$$\begin{aligned}
p(0,0) &= 0.5\times 0.75 = 0.375 \\
p(0,1) &= 0.5\times 0.25 = 0.125 \\
p(1,0) &= 0.5\times 0.25 = 0.125 \\
p(1,1) &= 0.5\times 0.75 = 0.375
\end{aligned}$$

计算各行的熵：
- 行1 $(0.9,0.1)$：$H = H(0.1) = -0.9\log0.9 - 0.1\log0.1$
- 行2 $(0.7,0.3)$：$H = H(0.3)$
- 行3 $(0.3,0.7)$：$H = H(0.3)$（对称）
- 行4 $(0.1,0.9)$：$H = H(0.1)$（对称）

$$H(X_3|X_1X_2) = 2\times 0.375\cdot H(0.1) + 2\times 0.125\cdot H(0.3) = 0.572 \text{ bit}$$

**(b) 联合熵通项：**

$$H(X_1\cdots X_n) = 1 + 0.811 + (n-2)\times 0.572 = 1.811 + 0.572(n-2) \text{ bit}$$

**(c) 熵率：**

$$H_n = \frac{1}{n}[1.811 + 0.572(n-2)] = 0.572 + \frac{1.811 - 2\times 0.572}{n} = 0.572 + \frac{0.667}{n} \text{ bit}$$

**(d) 极限熵：**

$$H_{\infty} = H(X_3|X_1X_2) = 0.572 \text{ bit}$$

**解法要点**：二阶Markov的信源展开公式 = $H(X_1) + H(X_2|X_1) + (n-2)H_{\infty}$。联合概率 $p(x_1,x_2)$ 必须正确计算才能加权条件熵。

---

### 复习题18：高斯信道差熵互信息

**题目**：已知高斯信道 $p(y_1|x_1)=p(z_1)=\frac{1}{\sqrt{2/e}}e^{-\frac{\pi e}{2}z_1^2}$。
1. 求噪声差熵 $h(Y_1|X_1)$；
2. 求输入 $p(x_1)=\frac{1}{\sqrt{6/e}}e^{-\frac{\pi e}{6}x_1^2}$ 时的平均互信息 $I(X_1;Y_1)$。

**预备公式**：
- 高斯分布差熵：$h \sim \mathcal{N}(0,\sigma^2)$ → $h = \frac{1}{2}\log(2\pi e \sigma^2)$
- 方差识别：$p(x)=\frac{1}{\sqrt{2\pi\sigma^2}}e^{-\frac{x^2}{2\sigma^2}}$，比较参数得 $\sigma^2$
- 加性高斯信道：$Y_1 = X_1 + Z_1$，$\sigma_Y^2 = \sigma_X^2 + \sigma_Z^2$
- 互信息：$I(X_1;Y_1) = h(Y_1) - h(Y_1|X_1) = h(Y_1) - h(Z_1)$

**完整解答**：

**(a) 识别各分布的方差：**

对 $p(z_1) = \frac{1}{\sqrt{2/e}} e^{-\frac{\pi e}{2}z_1^2}$：

标准高斯形式：$\frac{1}{\sqrt{2\pi\sigma^2}} e^{-\frac{z^2}{2\sigma^2}}$

比较参数：$\frac{1}{2\sigma^2} = \frac{\pi e}{2}$ ⇒ $\sigma^2 = \frac{1}{\pi e}$

故 $N_1 = \sigma_{Z_1}^2 = \frac{1}{\pi e}$。

对 $p(x_1) = \frac{1}{\sqrt{6/e}} e^{-\frac{\pi e}{6}x_1^2}$：

$\frac{1}{2\sigma^2} = \frac{\pi e}{6}$ ⇒ $\sigma^2 = \frac{3}{\pi e}$

故 $P_1 = \sigma_{X_1}^2 = \frac{3}{\pi e}$。

**(b) 噪声差熵：**

$$\begin{aligned}
h(Y_1|X_1) = h(Z_1) &= \frac{1}{2}\log(2\pi e N_1) \\
&= \frac{1}{2}\log(2\pi e \cdot \frac{1}{\pi e}) \\
&= \frac{1}{2}\log 2 = 0.5 \text{ bit}
\end{aligned}$$

**(c) 输出分布**：$Y_1 = X_1 + Z_1$，$\sigma_{Y_1}^2 = P_1 + N_1 = \frac{3}{\pi e} + \frac{1}{\pi e} = \frac{4}{\pi e}$

$p(y_1) = \frac{1}{\sqrt{8/e}} e^{-\frac{\pi e}{8}y_1^2}$

$$h(Y_1) = \frac{1}{2}\log(2\pi e \cdot \frac{4}{\pi e}) = \frac{1}{2}\log 8 = 1.5 \text{ bit}$$

**(d) 互信息：**

$$I(X_1;Y_1) = h(Y_1) - h(Y_1|X_1) = 1.5 - 0.5 = 1 \text{ bit}$$

**解法要点**：高斯分布参数识别是关键。标准形式 $\frac{1}{\sqrt{2\pi\sigma^2}} e^{-x^2/(2\sigma^2)}$与非标准形式的系数比较：指数部分 $\frac{x^2}{2\sigma^2}$ 必须与给定参数对齐以求出 $\sigma^2$。

---

## 解法总结

### Markov信源熵计算三步法
1. **链式展开**：用马尔可夫阶数截断（$k$阶则条件熵回到 $H(X_{k+1}|X_1\cdots X_k)$）
2. **计算条件熵**：$H(X_k|X_{k-1}\cdots) = \sum_{\text{历史状态}} p(\text{历史}) \cdot H(\text{该行转移概率})$
3. **通项公式**：$H(X_1\cdots X_n) = H(X_1) + \cdots + H(X_k|X_1\cdots X_{k-1}) + (n-k)H_{\infty}$

### 高斯差熵计算关键步骤
1. **识别方差**：将 $p(x)$ 匹配到 $\frac{1}{\sqrt{2\pi\sigma^2}}e^{-x^2/(2\sigma^2)}$，求出 $\sigma^2$
2. **差熵公式**：$h = \frac{1}{2}\log(2\pi e\sigma^2)$
3. **互信息**：加性信道 $I(X;Y)=h(Y)-h(Z)$；一般情况 $I(X;Y)=h(Y)-h(Y|X)$

### 常用数值速查
| 表达式 | 等价形式 | 值 |
|--------|---------|-----|
| $H(0.5,0.5)$ | $\log 2$ | 1 bit |
| $H(0.75,0.25)$ | — | 0.811 bit |
| $H(0.9,0.1)$ | — | 0.469 bit |
| $\frac{1}{2}\log 2$ | — | 0.5 bit |
| $\frac{1}{2}\log 8$ | — | 1.5 bit |
