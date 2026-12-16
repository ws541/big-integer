# integerb 宏分层依赖树索引

## 内存约定

### integer

最高位非 0，除非是 0；0 的符号 `+`/`-` 均可。

### floatb

- `NUM` 的 LOW 到最高位（最高位非 0，除非是 0；0 的符号 `+`/`-` 均可），底部 `ZERO` 个已知 0，整体表示为 `NUM * BASE^EXP`。
- 最低有效位同时作为最低输入可分辨精度（即其以下位未知），并据此在 `+`/`-`/`*`/`/` 和超越函数中自动传递有效数字长度：结果长度取尽可能「输入最低分辨率 limb 变化 1 而结果不变的部分」。
- 精度保证：单次运算后 `validlength` 保证好于倒数第 2 低位 limb 数字差 1；在 `strict=0` 模式下 `fln`、`fexp` 保证好于倒数第 3 低位 limb 数字差 1。


## 宏层总览

库的目标:
- 作为算法索引和最小可复现示例,为高精度库提供灵感,正确性经过ai的海量验证
- 代码信息高度压缩,可读性极低,但是由于自包含,可以让ai作为中转理解
- 有些接口为了高度复用或者演示意义公开,但是对输入有要求
- 请看int128版本因为有些修复,改善没有反向映射回2^28版本

```text
宏层
├─ shulun
│  ├─ shulun=0 公共基础（fudian=0 复用）
│  ├─ shulun=1 #if shulun>0 新增
│  └─ shulun=2 #if shulun>1 新增，删低层依赖
└─ fudian
   ├─ fudian=0 无新增
   ├─ fudian=1 #if fudian>0 新增，删低层依赖
   └─ fudian=2 #if fudian>1 新增，删低层依赖
```

## shulun=0（公共基础；fudian=0 也复用此层）

基础整数 / FFT / 乘法 / 除法 / 根 / 基础原语；不含 shulun>0 新增函数。

### 整数入口

```text
整数入口
├─ integer::operator* — 乘法入口
│  └─ karamul — 乘法分派
├─ integer::operator/ — 除法入口
│  └─ divide — 除法分派
├─ integer::operator% — 取模入口
│  └─ divide — 除法分派
├─ integer::operator%= — 原地取模
├─ integer::operator+ — 加法入口
│  └─ addorsub — 有符号加减
├─ integer::operator- — 减法入口
│  └─ addorsub — 有符号加减
└─ integer::operator-（一元） — 取负
```

### 乘法 / FFT / NTT

```text
karamul — 乘法算法选择分派
├─ multiply — 逐项卷积
│  └─ dot4 — 4项点积累加
├─ square — 平方专用卷积
├─ shiftmul — 截断精度乘法
├─ fftmul — FFT乘法
│  ├─ fft_align_k_for_len — 按长度选分块k
│  ├─ fft_align_truncgroups_by_len — 按k对齐截断组
│  ├─ fft_trunc — 截断前向FFT
│  │  └─ fft_need_overlap — 蝶形块相交判断
│  ├─ fft — 分裂基前向FFT
│  │  └─ table — 旋转因子表
│  ├─ middle — 频谱点乘
│  │  ├─ c2::first — 普通c2点乘
│  │  ├─ c2::second — 旋转c2点乘
│  │  ├─ c2::t — c2两点蝶形
│  │  │  └─ d2::t — 二分量两点蝶形
│  │  └─ ifft_trunc — 截断逆FFT
│  ├─ ifft_trunc — 截断逆FFT
│  │  ├─ ifft — 分裂基逆FFT
│  │  ├─ ifft_truncate1_c2 — 混合向量截断逆
│  │  │  └─ ifft — 基4逆FFT
│  │  └─ ifft_trunc_neg — 截断旋转因子取负
│  └─ b15rrii(view,n) — 整数转4×15位
└─ nttmul — NTT乘法
   ├─ mk — 系数分块
   ├─ ntt_dfs — 前向NTT
   │  ├─ transform2_fermat — 加减蝶形
   │  ├─ mulBasepowmod_fermat — 乘旋转因子
   │  └─ neg_fermat — Fermat取负
   ├─ intt_dfs — 逆向NTT
   │  ├─ transform2_fermat — 加减蝶形
   │  └─ mulBasepowmod_fermat — 乘旋转因子
   ├─ intt_trunc — 截断逆NTT
   │  ├─ transform2_fermat — 加减蝶形
   │  ├─ mulBasepowmod_fermat — 乘旋转因子
   │  ├─ intt_dfs — 完整逆NTT
   │  └─ invlen_fermat — 逆变换归一化
   │     ├─ mod_fermat — 模约减
   │     └─ mulBasepowmod_fermat — 乘旋转因子
   ├─ Wi — 旋转因子生成
   ├─ b15rrii(ll*,mlog2,c2*) — 60位系数转c2
   ├─ fft — 局部点乘复用
   └─ ifft — 局部点乘复用
```

### 除法 / 倒数

```text
divide — 除法策略分派
├─ div_bz — BZ分块除法
│  └─ div_4n_2n — 4n/2n递归
│     ├─ div_3n_2n — 3n/2n递归
│     │  ├─ div_short — 短除
│     │  ├─ qlen_overflow — 商溢出检查
│     │  ├─ karamul — 乘法
│     │  └─ ↻ div_4n_2n — 递归
│     └─ div_short — 短除
├─ div_newton — Newton除法
│  ├─ reciprocal — Newton求倒数
│  │  ├─ shiftmul — 截断乘法
│  │  └─ div_native — 原生除法
│  ├─ shiftmul — 截断乘法
│  ├─ karamul — 乘法
│  └─ div_native — 尾步原生除法
├─ div_native — 原生长除法
│  └─ quotient — 逐位估商
└─ mod_positive — 取非负余数
   └─ divide — 取模后修正
```

### 根 / 幂 / 乘积树

```text
根 / 幂 / 乘积树
├─ isqrt — 平方根入口
│  ├─ sqrtsmall — 小整数平方根
│  │  └─ div_native — 原生除法
│  └─ sqrtdc — 分治平方根
│     ├─ ↻ sqrtdc — 递归
│     ├─ divide — 除法
│     └─ sqrtsmall — 小规模回退
├─ root — m次整数根
│  ├─ shiftpow — 截断高精度幂
│  │  └─ shiftmul — 截断乘法
│  ├─ divide — Newton修正
│  ├─ div_native — 小规模修正
│  └─ isqrt — m=2特化
├─ power(integer,integer) — 普通整数幂
│  └─ karamul — 乘法
└─ mul_core — 乘积树归并
   └─ karamul — 乘法
```

### 基础原语

```text
基础原语
├─ 表示与转换
│  ├─ integer(const std::string&) — 十进制串解析
│  ├─ e18tob60 — 1e18进制转2^60
│  ├─ toi128 — 转i128
│  ├─ getlog — 估算自然对数
│  └─ tostring — 十进制/科学计数输出
├─ 比较与加减
│  ├─ absbigger — 绝对值比较
│  ├─ addorsub — 有符号加减
│  │  └─ abssub — 绝对值减法
│  ├─ shiftadd — 加左移视图
│  └─ addsmall — 加减小整数
├─ 位移与2幂
│  ├─ shift — 左/右移位
│  ├─ mod2pow — 取低n位
│  ├─ div2pow — 除2^n
│  ├─ mul2pow — 乘2^n
│  └─ ctz — 尾随零计数
├─ 128位/固定除数
│  ├─ ib_mulhi128 — 128位乘取高64位
│  ├─ ib_mullo128 — 128位乘取低128位
│  └─ ib_divrem_preinv — 预逆元求商余
└─ 变换缓存
   ├─ trycatch — 置除数缓存状态
   └─ endcatch — 清理变换缓存
```

## shulun=1（#if shulun>0 新增）

只列本层新增；对 shulun=0 的依赖不再重复。

### 组合数 / 阶乘

```text
组合数 / 阶乘
├─ C — 二项式系数
│  ├─ A — 下降阶乘
│  │  └─ A_core — 下降阶乘核心
│  │     └─ C_core — 组合数核心
│  └─ C_core — 组合数核心
├─ fac — 阶乘
│  ├─ A_core — 下降阶乘核心
│  └─ C_core — 组合数核心
└─ mul(vector<integer>&) — 乘积树入口
```

### GCD / Jacobi / 逆元（低层依赖已删）

```text
GCD / Jacobi / 逆元
├─ gcd — 最大公约数
│  ├─ hgcd — 半GCD递归
│  │  ├─ lehmer — Lehmer快速步
│  │  │  ├─ lehmer_core — Lehmer矩阵连消核心
│  │  │  │  └─ gcdshift1_inplace — 原地矩阵变换
│  │  │  └─ gethigh_shift_ll — 取高位缩到55位
│  │  │     └─ gethigh — 取最高约120位
│  │  ├─ gcdshift1 — 2x2矩阵变换
│  │  ├─ gcdshift2 — 同时变换两组
│  │  └─ gcdshift3 — 高位段加回
│  └─ lehmer — Lehmer快速步
│     ├─ lehmer_core — Lehmer矩阵连消核心
│     │  └─ gcdshift1_inplace — 原地矩阵变换
│     └─ gethigh_shift_ll — 取高位缩到55位
│        └─ gethigh — 取最高约120位
├─ euclid — 扩展欧几里得
│  ├─ hgcd — 半GCD递归
│  ├─ lehmer — Lehmer快速步
│  ├─ gcdshift — 一次行变换
│  └─ gcdshift2 — 同时变换两组
├─ inv — 模逆
│  └─ euclid — 扩展欧几里得
├─ invbasepower — 模base^m逆
└─ jacobi — Jacobi符号
   ├─ gethigh — 取最高约120位
   └─ jacobi_lehmer — Jacobi的Lehmer加速
      └─ gcdshift1_inplace — 原地矩阵变换
```

### 模运算 / 模幂（低层依赖已删）

```text
power(x,n,p) — 模幂入口
├─ exponent — 指数滑动窗口编码
├─ getw — 窗口宽度选择
├─ mont — Montgomery模幂
│  ├─ mont::init — 初始化Montgomery参数
│  │  └─ invbasepower — 模base^m逆
│  ├─ mont::fastmod — 取低m个limb模视图
│  ├─ mont::karamulchoosemultiply — 乘法路径判断
│  ├─ mont::in — 转入Montgomery域
│  ├─ mont::out — Montgomery约化
│  ├─ mont::add — 模加
│  ├─ mont::sub — 模减
│  ├─ mont::pow_binary — 二进制模幂
│  └─ mont::pow_exponent — 滑动窗口模幂
├─ mod::mod — 按奇偶分解模数
│  ├─ mont — 奇数部分
│  ├─ mod::pow_exponent_m — 模2^m的幂
│  ├─ mod::in — 拆分输入
│  ├─ mod::mul — 两分量模乘
│  ├─ mod::add — 两分量模加
│  ├─ mod::sub — 两分量模减
│  ├─ mod::out — 合并两分量
│  ├─ mod::pow_exponent — 双分量窗口模幂
│  ├─ mod::one — 双分量1
│  ├─ mod::zero — 双分量0
│  └─ invbasepower — 模base^m逆
└─ mont — 供素性/离散对数复用
```

## shulun=2（#if shulun>1 新增）

只列本层新增；shulun=0 和 shulun=1 的函数依赖不再重复。

### 素性 / 分解 / 数论（低层依赖已删）

```text
素性 / 分解 / 数论
├─ factor — 因子分解
│  ├─ Pollard-rho — 随机因子搜索
│  └─ QS — 二次筛路径
│     ├─ qsinit — 二次筛初始化
│     │  └─ shanks_sqrt — 模素数平方根
│     ├─ qsgeta — 选a并构造CRT
│     │  └─ inv_fsp — 费马小定理模逆
│     ├─ qsgetb — 枚举同余b
│     └─ qsseive — 筛光滑候选
├─ isprime — 组合素性判定
│  ├─ miller — Miller-Rabin测试
│  │  └─ inside — 小素数成员判断
│  └─ lucas — Lucas素性测试
├─ primepow — 判断素数幂
│  └─ isprime — 组合素性
├─ euler — Euler φ
│  ├─ primepow — 素数幂
│  └─ factor — 分解
├─ euler_ — 收集φ的素因子
│  └─ euler — Euler φ
├─ mobius — Möbius函数
│  ├─ primepow — 素数幂
│  └─ factor — 分解
├─ primeroot — 模素数原根
│  └─ euler — Euler φ
├─ order — 乘法阶
└─ fib — 快速倍增Fibonacci
```

### 离散对数（低层依赖已删）

```text
dlsolver::dlogp — 离散对数总入口
├─ indexcalculus::dlogr — 指标计算求对数
│  ├─ indexcalculus::smooth — 因子基试分解
│  ├─ indexcalculus 构造 — 构造并初始化
│  │  ├─ indexcalculus::prepare — 因子基/对数初始化
│  │  │  └─ inv_fsp — 费马小定理模逆
│  │  └─ indexcalculus::init — 筛关系并解方程
│  │     ├─ indexcalculus::smooth — 因子基分解
│  │     └─ ax_by_pp — 模pp线性组合
│  └─ ...
├─ dlsolver::hellman — Pohlig-Hellman
│  ├─ dlsolver::bsgs — 大步小步
│  └─ dlsolver::ord — 元素阶
├─ dlsolver::bsgs — 大步小步
├─ dlsolver::ord — 元素阶
└─ dlsolver 构造 — 分解p-1并初始化
   ├─ euler — Euler φ
   ├─ primeroot — 原根
   └─ indexcalculus 构造 — 指标计算初始化
```

## fudian=0

无新增函数；整数部分由 shulun=0/1/2 提供。

## fudian=1（#if fudian>0 新增）

只列 floatb 层新增；整数基础 / shulun 低层函数不再重复。

### floatb（低层依赖已删）

```text
floatb
├─ 表达式树
│  ├─ expr::getinfo — 汇总精度需求
│  ├─ expr::setinfo — 下发节点精度
│  ├─ expr::cal — 递归求值
│  ├─ expr::destroy — 释放表达式树
│  ├─ expr::operator+ — 构造加法节点
│  ├─ expr::operator- — 构造减法节点
│  ├─ expr::operator* — 构造乘法节点
│  ├─ expr::operator/ — 构造除法节点
│  ├─ expr::operator floatb — 触发表达式求值
│  ├─ floatb::operator+ — 包装为加法节点
│  ├─ floatb::operator- — 包装为减法节点
│  ├─ floatb::operator* — 包装为乘法节点
│  ├─ floatb::operator/ — 包装为除法节点
│  ├─ fpow — 构造幂节点
│  └─ froot — 构造根节点
├─ 精度/视图
│  ├─ floatb::foldzero — 压缩低位零
│  ├─ floatb::clear — 截掉低指数位
│  ├─ floatb::getlog — 估算自然对数
│  ├─ floatb::validlength — 有效limb数
│  ├─ floatb::setvalidlength — 设定有效limb数
│  ├─ floatb::getview — 取有效视图
│  ├─ floatb::leftshiftview — 左移有效视图
│  ├─ floatb::clearview — 按指数截取视图
│  ├─ floatb::from — 按指定精度截取
│  └─ floatb::absbigger — 浮点绝对值比较
├─ 算术
│  ├─ floatb::addorsub — 浮点加减
│  ├─ floatb::multiply — 浮点乘法
│  ├─ floatb::divide — 浮点除法
│  │  └─ floatb::divide_core — 浮点除内核
│  │     └─ floatb::div_native — 浮点原生除法
│  │        └─ floatb::quotient — 定长浮点商
│  ├─ floatb::intdiv — 浮点整数商余
│  ├─ floatb::calpower — 浮点整数幂
│  │  ├─ floatb::multiply — 浮点乘法
│  │  └─ floatb::divide — 浮点除法
│  └─ floatb::calroot — 浮点n次根
└─ 字符串/输出
   ├─ floatb::stringtob60 — 科学计数串转2^60
   ├─ floatb(const std::string&) — 字符串构造
   └─ floatb::tostring — 按有效位输出
```

## fudian=2（#if fudian>1 新增）

只列 mathb/SmallFixed 层新增；floatb 与整数基础依赖不再重复。

### mathb（低层依赖已删）

```text
mathb
├─ ln
│  └─ ln_useagm — AGM求ln
│     ├─ getpi — π缓存
│     │  └─ chudnovsky — Chudnovsky π级数
│     │     └─ samesign_sum — 同号级数二叉合并
│     ├─ getln2 — ln2缓存
│     │  └─ atanh_1divm_mulm — atanh(1/m)·m级数
│     │     └─ samesign_sum — 同号级数二叉合并
│     └─ agm — 算术几何平均
│        └─ samelimb — 相同高位计数
├─ exp
│  └─ exp_usebs — 范围压缩+级数
│     ├─ exp_bst — 二进制分裂exp级数
│     │  └─ samesign_sum — 同号级数二叉合并
│     └─ SmallFixed::exp — 小精度定点exp
├─ atan
│  └─ atan_usebs — 参数压缩+级数
│     ├─ atan_m_divm — atan(m)/m级数
│     │  └─ samesign_sum — 同号级数二叉合并
│     ├─ getpi — 大参数换元
│     └─ SmallFixed::atan — 小精度定点atan
├─ sin/cos
│  └─ sincos_usebs — 规约+级数
│     ├─ mod_pidiv2 — 模π/2规约
│     │  └─ getpi — π缓存
│     ├─ sinx_divx — sin(x)/x级数
│     │  └─ samesign_sum — 同号级数二叉合并
│     └─ SmallFixed::sincos — 小精度定点sin/cos
├─ SmallFixed — 小精度定点
│  ├─ SmallFixed::mul — 定点乘法
│  ├─ SmallFixed::sqr — 定点平方
│  ├─ SmallFixed::add — 定点加法
│  ├─ SmallFixed::sub — 定点减法
│  ├─ SmallFixed::sub_one — 定点减1
│  ├─ SmallFixed::shl1 — 定点左移1位
│  ├─ SmallFixed::shr — 定点右移m位
│  ├─ SmallFixed::divsmall — 定点除小整数
│  ├─ SmallFixed::from_floatb — floatb转定点
│  ├─ SmallFixed::to_floatb — 定点转floatb
│  ├─ SmallFixed::one_minus_sq — 计算1-s²
│  ├─ SmallFixed::exp — 定点exp
│  ├─ SmallFixed::atan — 定点atan
│  └─ SmallFixed::sincos — 定点sin/cos
└─ 公开入口
   ├─ fln — 对数入口
   │  └─ ln_useagm — AGM求ln
   ├─ fexp — 指数入口
   │  └─ exp_usebs — 级数求exp
   ├─ fatan — 反正切入口
   │  └─ atan_usebs — 级数求atan
   ├─ fsin — 正弦入口
   │  └─ sincos_usebs — 级数求sin/cos
   ├─ fcos — 余弦入口
   │  └─ sincos_usebs — 级数求sin/cos
   └─ ftan — 正切入口
      └─ sincos_usebs — 级数求sin/cos
```

> 注：部分内容可能由AI生成
