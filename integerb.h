
#ifndef _INTEGERB_H_
#define _INTEGERB_H_
//使用此推荐编译指令快,一定编译成.a否则单次编译很慢
/*
# 1. 编译 .cpp 成 .o
g++ -O2 -march=native -c integerb.cpp -o integerb.o
# 2. 打包成静态库
ar rcs libintegerb.a integerb.o
# 3. 编译 a.cpp 并链接
g++ -O2 a.cpp -L. -lintegerb -o a.exe
# 4. 运行
.\a.exe
*/
//isprime不提供试除,qs,dlsolver是玩具级
//非通用接口对输入可能有要求,例如div_newton,recip,div_bz对商最小长度有要求,公开这种接口是因为具有演示意义或者外部需要复用
//参考来源:
//用户withsky(github)的fft和divbz,view
//mathu的介绍
//网上的个人实现
//ai辅助推导
//mpfr,flint,python
//大量实现是自推导原理(比如root,lehmer的shift2),经过海量验证,但是无法保证一定正确
//[Console]::OutputEncoding = [System.Text.Encoding]::UTF8
#include <cstdio>
#include <vector>
#include <cmath>
#include <complex>
#include <string>
#include <cstddef>
#include <cstdlib>
#include <new>
#define shulun 2
#define fudian 2
typedef long long ll;
typedef unsigned long long ull;
typedef std::complex<double> cd;
typedef unsigned char uc;
const int log2lenmax = 20, lenmax = 1 << log2lenmax, halflen = lenmax >> 1, e8 = 100000000;
//你可以调小log2lenmax,会初始表小一点,慢一倍左右(更早进入nttmul分支),但是不能大于20
//log2lenmax =13足以胜任10,000,000!任务(48s,如果是默认20要19s)
constexpr int Blen = 28, Base = 1 << Blen, Bmask = Base - 1, Flen = Blen >> 1, Fmask = (1 << Flen) - 1;
const double fftpi = 3.1415926535897932384626433832795, logBase = log(Base);
struct c2
{
private:
    struct d2
    {
    public:
        double a, b;
        d2() = default;
        constexpr d2(double x, double y) :a(x), b(y) {};
        d2 operator+(const d2& t) { return d2(a + t.a, b + t.b); }
        d2 operator-(const d2& t) { return d2(a - t.a, b - t.b); }
        d2 operator*(const d2& t) { return d2(a * t.a, b * t.b); }
        void  t() { double u = a + b, v = a - b; a = u, b = v; }
        d2 operator*(double t) { return d2(a * t, b * t); }
    };
public:
    d2 r, i;
    c2() = default;
    constexpr c2(const d2& x, const d2& y) :r(x), i(y) {};
    c2(const cd& x, const cd& y) { r.a = real(x), i.a = imag(x), r.b = real(y), i.b = imag(y); }
    c2 operator+(const c2& t) { return c2(r + t.r, i + t.i); }
    c2 operator-(const c2& t) { return c2(r - t.r, i - t.i); }
    c2 mul(const double& t) { return c2(r * t, i * t); }
    c2 mul(const c2& t) { return c2(r * t.r - i * t.i, i * t.r + r * t.i); }
    c2 mulconj(const c2& t) { return c2(r * t.r + i * t.i, i * t.r - r * t.i); }
    void swapabconj()
    {
        std::swap(r.a, r.b);
        double u = -i.a;
        i.a = -i.b, i.b = u;
    }
    void bmulj() { double u = r.b; r.b = -i.b, i.b = u; }
    void bmulnegj() { double u = r.b; r.b = i.b, i.b = -u; }
    void mulj()
    {
        double u = r.a, v = r.b;
        r.a = -i.a, r.b = -i.b, i.a = u, i.b = v;
    }
    void mulnegj()
    {
        double u = r.a, v = r.b;
        r.a = i.a, r.b = i.b, i.a = -u, i.b = -v;
    }
    void t() { r.t(), i.t(); }
    void first(const c2& y);
    void second(const c2& y);
};
// 全局表与常量（定义在 .cpp）
extern std::vector<double> table1;
extern std::vector<double> table3;
extern std::vector<cd> unit;
extern cd tb[log2lenmax];
// 自由函数
std::vector<double> table(int f);
void fft(c2* x, int n);
void ifft(c2* x, int n);
void middle(c2* xx, c2* yy, int n4);
constexpr ull dot4(const int* a, const int* b)
{
    return (ull)a[0] * b[0]
        + (ull)a[1] * b[-1]
        + (ull)a[2] * b[-2]
        + (ull)a[3] * b[-3];
}

// ---- 小整数内存池 allocator（非线程安全，与 integerb 本身一致）----
class intpool_alloc
{
public:
    using value_type = int;
    intpool_alloc() = default;
    intpool_alloc(const intpool_alloc&) = default;
    int* allocate(std::size_t n);
    void deallocate(int* p, std::size_t n);
    bool operator==(const intpool_alloc&) const { return true; }
    template<class U> struct rebind { typedef intpool_alloc other; };
    bool operator!=(const intpool_alloc&) const { return false; }
};

class integer
{
public:
    struct view
    {
    public:
        const int* ptr;
        int len;
        int sign;
        view() { sign = -1; }//千万不要改1,否则lastview状态错误,fft会出现诡异情况
        view(const integer& x) { ptr = x.num.data(), len = x.num.size(), sign = x.sign; }
        view(const int* a, int start, int end, int s) {
            while (end > start && a[end] == 0) { end--; }
            ptr = a + start;
            len = end - start + 1;
            sign = s;
        }
        view(const view& x, int leftshift) {
            ptr = x.ptr + leftshift;
            len = x.len - leftshift;
            if (len < 1 || leftshift < 0) { std::fputs("view leftshift", stdout); exit(0); }
            sign = x.sign;
        }
    };
private:
    static view lastview;
    static double* lasty;
    static integer multiply(const int* a, int la, const int* b, int lb, int sign, int i = 0, int iend = 1 << 30);
    static void square(const int* a, int la, integer& c, int i = 0, int iend = 1 << 30);
    template <bool WantQ>
    void quotient(const view& a, const view& b, integer& now);
    static void div_short(int* anum, int alen, const int* bnum, int blen, integer& q, int qstart);
    static void div_4n_2n(int* anum, int alen, const int* bnum, int blen, integer& q, int qstart);
    static bool qlen_overflow(int* anum, int alen, const int* bnum, int blen, integer& q, int qstart);
    static void div_3n_2n(int* anum, int alen, const int* bnum, int blen, integer& q, int qstart);
    static void transform2_fermat(int* a, int* b, int m);
    static void neg_fermat(int* a, int* out, int m);
    static void mulBasepowmod_fermat(int* a, int q, int r, int m, int* tmp);
    static void mod_fermat(int* in, int* out, int m, int lb);
    static void ntt_dfs(int* x, int mlog2, int lenlog2, int* tmp);
    static void intt_dfs(int* x, int mlog2, int lenlog2, int* tmp);
    static void invlen_fermat(int* x, int mlog2, int lenlog2, int* tmp);
    static int* mk(const view& a, int k, int m, int len);
    static cd Wi(int i, int& index, int& ilog2, int mlog2);
    static void b14rrii(int* l, int mlog2, c2* xx);
    static double* b14rrii(const view& a, int n);
    static void trycatch();//危险
    static void endcatch();
    static integer sqrtsmall(const integer::view& n, integer& res, bool needres);
    static integer sqrtdc(const integer::view& n, integer& res, bool needres);
public:
    int sign = 1;
    std::vector<int, intpool_alloc> num;
    integer() {};
    integer(integer&& other) noexcept;
    integer(const integer& other);
    integer& operator=(integer&& other) noexcept;
    integer& operator=(const integer& other);
    integer(const view& v);
    integer(ll n);
    integer(const std::string& s);
    void e8tob28();
    void get();
    ll toll() const;
    double getlog() const;
    std::string tostring(int m = 0, int floatbe8 = 0) const;
    void print(bool stdendl = 1, int m = 5) const;
    bool absbigger(const view& that, bool equal) const;
    integer operator-() const;
    integer operator+(const integer& that) const;
    integer operator-(const integer& that) const;
    integer operator*(const integer& that) const;
    integer operator/(const integer& that) const;
    integer operator%(const integer& that) const;
    void operator%=(const integer& that);
    void shiftadd(const view& b, int i);
    static int abssub(int* a, int la, const int* b, int lb, int bshift = 0);
    template <bool WantQ>
    static integer div_native(const view& a, const view& b, integer& r);
    static integer addorsub(const int* a, int la, int asign, const int* b, int lb, int bsign, bool isadd);
    static integer karamul(view a, view b, int i = 0, int iend = 1 << 30);
    static integer shiftmul(const view& a, const view& b, int need, int& offset);
    static integer fftmul(const view& a, const view& b);
    static integer nttmul(const view& a, const view& b);
    static integer reciprocal(const view& n, int l);
    integer isqrt(bool floor = 1) const;
    integer root(int m, bool floor = 1, int zero = 0) const;
    static integer shiftpow(const integer& x, int n, int need, int& b);
    static integer div_newton(const view& a, const view& b, integer& r, int bzero = 0, bool eps = 0);
    static integer div_bz(const view& a, const view& b, integer& r);
    static integer divide(const view& a, const view& b, integer& r, bool wantq = 1);
    integer mod_positive(const integer& b) const;
    int ctz() const;
    void mod2pow(int n);
    void div2pow(int n);
    void mul2pow(int n);
    integer shift(int n) const;
    void addsmall(int n);
    static void mul_core(std::vector<integer>& level, int& zeros);
};
integer power(const integer& b, const integer& c);
// 自由函数声明（类外）
#if  shulun>0
integer C_core(int e, int s, int e_s, int& zeros);
integer mul(std::vector<integer>& level);
integer A_core(int e, int s, int& zeros);
integer A(int e, int s);
integer fac(int n);
integer C(int e, int s);
void gcdshift(integer& x, integer& y, const integer& q);
void gcdshift1(integer& x, integer& y, const integer& A, const integer& B, const integer& C, const integer& D);
void gcdshift2(integer& a, integer& b, integer& c, integer& d,
    const integer& A, const integer& B, const integer& C, const integer& D);
void gcdshift1_inplace(integer& x, integer& y, ll A, ll B, ll C, ll D);
void gcdshift3(integer& x, integer& xn, int m);
void gethigh(integer& x, integer& y, ll& xh, ll& yh);
bool lehmer(integer& x, integer& y, integer* a, integer* b, integer* c, integer* d);
int jacobi(const integer& a, const integer& b);
template <bool flag = 1>
void hgcd(integer& x, integer& y, integer* a, integer* b, integer* c, integer* d);
integer gcd(const integer& m, const integer& n);
integer euclid(const integer& m, const integer& n, integer& a, integer& c);
integer inv(const integer& a, const integer& p);
integer invbasepower(const integer& a, int m);
class mont
{
private:
    integer a, b;
    int m;
    integer::view fastmod(const integer& x);
    static bool karamulchoosemultiply(integer::view a, integer::view b);
public:
    integer f, p;
    mont() {}
    void init();
    integer out(const integer& x);
    integer in(const integer& x);
    integer add(const integer& u, const integer& v);
    integer sub(const integer& u, const integer& v);
    integer pow_binary(const integer& x, const integer& y);
    integer pow_exponent(const integer& u, const std::vector<int>& l, int w);
};
struct pairs
{
    integer f;
    integer s;
};
class mod
{
private:
    integer key;
    int a1, m;
    integer pow_exponent_m(const integer& u, const std::vector<int>& l, int w);
public:
    mont a;
    mod(const integer& x);
    pairs in(const integer& x);
    pairs mul(const pairs& u, const pairs& v);
    pairs add(const pairs& u, const pairs& v);
    pairs sub(const pairs& u, const pairs& v);
    integer out(const pairs& u);
    pairs one();
    pairs zero();
    pairs pow_exponent(const pairs& x, const std::vector<int>& l, int w = 5);
};
std::vector<int> exponent(const integer& a, int w = 5);
int getw(const integer& n);
integer power(const integer& x, const integer& n, const integer& p);
#endif
#if shulun>1
#include<unordered_map>
bool inside(int k, const std::initializer_list<int>& t);
bool miller(const integer& n, const std::initializer_list<int> t = { 2, 3, 5, 7, 11, 13, 17 });
bool lucas(const integer& x);
bool isprime(const integer& x);
integer shanks_sqrt(const integer& a, const integer& p);
int inv_fsp(int q, int p);
void qsinit(integer& d, const integer& n, std::vector<int>& prime, std::vector<int>& root, std::vector<uc>& logp, uc& bound, mont& q, int& m);
bool qsgeta(std::vector<int>& index, std::vector<int>& prime, std::vector<int>& inva,
    std::vector<int>& root, int& start, int& gap, std::vector<integer>& crtbase, integer& a, integer& d, integer& b);
bool qsgetb(int& cnt, std::vector<int>& index, std::vector<integer>& crtbase, integer& a, integer& b);
void qsseive(std::vector<int>& root, std::vector<int>& inva, std::vector<int>& prime, std::vector<uc>& logp, std::vector<uc>& pos, std::vector<uc>& neg, integer& b, int m);
integer factor(const integer& n, bool& pollard);
integer primepow(const integer& x);
integer euler(const integer& x, std::vector<integer>* l = 0, bool p = 1);
integer euler_(const integer& n, std::vector<integer>& l0);
int mobius(const integer& x, bool p = 1);
int primeroot(const integer& p, const std::vector<integer>* k0 = 0);
integer order(const integer& a, const integer& n, integer phi, const std::vector<integer>& l0);
pairs fib(int n);
integer ax_by_pp(const integer& a, const integer& x, const integer& b, const integer& y, std::vector<ll>& ans, const integer& pp);
class indexcalculus
{
private:
    std::vector<integer>dlogp;
    std::vector<int>flag;
    std::vector<uc>logp;
    int m;
    uc bound;
    bool smooth(integer tmp, std::vector<int>& right);
    void prepare();
public:
    int pr;
    integer pp;
    std::vector<int>prime;
    mont q;
    indexcalculus() {};
    indexcalculus(const integer& p0, int r0, const integer& cutoff = 1);
    void init(int r0);
    integer dlogr(const integer& x);
};
class dlsolver
{
private:
    std::vector<ll>l;
    indexcalculus ic;
    ll bsgs(const integer& a, const integer& b, int m);
    integer hellman(const integer& a, const integer& b);
    integer ord(const integer& a, std::vector<ll>* s = 0);
public:
    dlsolver(integer p);
    integer dlogp(const integer& a, const integer& b);
};
#endif
#if fudian>0
class floatb//(num.size-1~num.low,zero个0)*Base^exp,规范foldzero格式
{
private:
    static integer floatbtmp;
    static void quotient(const integer::view& a, const integer::view& b, int l, int azero, int  bzero, integer& ans);
    static  integer div_native(const integer::view& a, const integer::view& b, int l, int azero, int  bzero);
    static integer divide_core(const integer::view& a, const integer::view& b, int l, int azero, int  bzero);
    static integer stringtob28(const std::string& s, int& e1);
public:
    class expr
    {
    private:
        struct infomation
        {
        public:
            int lowexp, length;
            infomation() {}
        };
        void getinfo(int& guard);
        void setinfo();
        floatb cal(int guard) const;
        void destroy();
        expr* l = 0;
        expr* r = 0;
    public:
        expr() {}
        enum optype { LEAF, ADD, SUB, MUL, DIV, ROOT, POW } op;
        infomation info;
        const floatb* leaf = 0;
        int extra;
        expr(const floatb& a) { op = LEAF; leaf = &a, info.lowexp = a.EXP, info.length = a.validlength(); }
        expr operator+(const expr& b) const;
        expr operator-(const expr& b) const;
        expr operator*(const expr& b) const;
        expr operator/(const expr& b) const;
        operator floatb();
    };
#define fb(x) floatb::expr(floatb(#x))
    //floatb a=fb(34.56)*(fb(47.38)+fb(2.3))+froot(fb(3.7e456),99)+fb(34.557e123);
    //1.这里搭了一颗树,必须立即用floatb接收从而触发树从顶部释放,否则不仅树没释放,节点也悬空
    //2.精度传导对a*(b-c)对于b=c采用b-c=base^(min(b.exp,c.exp))理解
    //3.使用表达式树而不是调用函数自动精度管理
    static int fblen;//fb字符串构造精度(初始精度),超越函数输出validlen更长时限值
    integer NUM;
    int EXP = 0;
    int LOW = 0;
    int  ZERO = 0;
    floatb() {}
    floatb(const integer& a) :NUM(a) { foldzero(); }
    floatb(const integer& a, int validlen) : NUM(a) { setvalidlength(validlen); }
    floatb(const std::string& s);
    floatb(const floatb&) = default;
    floatb(floatb&&) noexcept = default;
    integer::view getview() const;
    integer::view leftshiftview(int& zero, int leftshift) const;
    integer::view clearview(int& zero, int& exp, int l) const;
    std::string tostring(int m = 0) const;
    floatb from(int validlen)const;
    void print(bool stdendl = 1, int m = 5) const;
    void get();
    double getlog() const;
    int validlength() const;
    void setvalidlength(int l);
    void foldzero();
    void clear(int lowexp);
    floatb& operator=(const floatb& other);
    floatb& operator=(floatb&&) noexcept = default;
    static floatb addorsub(const floatb& a, const floatb& b, bool add, int l);
    floatb divide(const floatb& b, int l) const;
    integer intdiv(const floatb& b, floatb& r, bool wantq = 1)const;
    floatb multiply(const floatb& b, int l) const;
    floatb calpower(int n, int l)const;
    floatb calroot(int n, int l)const;
    bool absbigger(const floatb& b, bool equal)const;
    expr operator+(const expr& b) const;
    expr operator-(const expr& b) const;
    expr operator*(const expr& b) const;
    expr operator/(const expr& b) const;
};
floatb::expr fpow(const floatb& a, int n);
floatb::expr froot(const floatb& a, int n);
#endif
#if fudian>1
class mathb
{
private:
    static floatb chudnovsky(int n, int need, bool pos);
    static floatb atanh_1divm_mulm(int m, int n, int need, bool odd);
    static  floatb atan_m_divm(const floatb& m4, const floatb& m2, int n, int need, bool odd);
    static floatb exp_bst(const floatb& x, int endexp, int need);
    static floatb sinx_divx(const floatb& x4, const floatb& x2, int endexp, int need, bool odd);
    static floatb mathbpi, mathbln2;
public:
    static bool strict;
    //strict=1严格保证每次运算validlength在所有函数各种输入下满足倒数第二个有效位至多偏差1且极少出现
    //但是ln和exp可能每次激进多扔掉1limb,导致累积起来丢失不可忽视
    //默认=0
    struct bst
    {
        int need;
        floatb  p, q, t, pextra;
        bool pflag = 0;
    };
    static void samesign_sum(std::vector<bst>& l, int need);
    static floatb getpi(int n);
    static int samelimb(const floatb& a, const floatb& b);
    static floatb agm(floatb a, floatb b, int l);
    static floatb getln2(int n);
    static int mod_pidiv2(floatb a, floatb& r);
    static floatb ln_useagm(const floatb& a);
    static floatb exp_usebs(const floatb& a);
    static floatb atan_usebs(const floatb& x);
    static floatb sincos_usebs(const floatb& x, bool returnsin, int l, floatb* another = 0);
};
floatb fln(const floatb& a);
floatb fexp(const floatb& a);
floatb fatan(const floatb& a);
floatb fsin(const floatb& a);
floatb fcos(const floatb& a);
floatb ftan(const floatb& a);
#endif
#endif
//g++ -O2 a.cpp -L. -lintegerb -I D:\mingw64download\mingw64\include -L D:\mingw64download\mingw64\lib -lgmp -lgmpxx -o a.exe
//g++ -O2 a.cpp -ID:/mycpp/third_party/mpfr/include -LD:/mycpp/third_party/mpfr/lib -lmpfr -I D:\mingw64download\mingw64\include -L D:\mingw64download\mingw64\lib -lgmp -lgmpxx -static -o a.exe
//对比用命令
/*
deepseekharness
8. 测试结论（2026-11）
--------------------------------------------------------------------------------
  正确性：
    · 整数四则 / isqrt / root(m 到 1e7) / gcd / euclid / jacobi / isprime
    · power（含偶数模 CRT）/ mont / mod 类 / shanks_sqrt / order / primeroot / euler
    · floatb 四则 + root/power + mathb 六函数
    以上约 90 万项对拍全部正确，包括极端构造（10⁷ 次根、35 万 limb、F(6001)、
    Carmichael 数、尾部零完全平方、偶数模）。

  已修复的两个 bug：
    · sqrtrem 的 view 偏移 1 —— 尾部零 >=112 bit 的完全平方 isqrt 会错
    · mont::out 读 u.num[m-1] 越界 —— 大模数下 power 结果随机（每次不同）

  建议：
    · 整数层可放心用
    · floatb 按 validlength()-2 声明精度，不要看 tostring 位数
    · power 避开 (n=0, p=1)
9.(12-2)
    通过海量测试验证strict=1下validlength在所有函数各种输入下满足倒数第二个有效位至多偏差1且极少出现
10.(12-9)
    修复dlop
11.(12-10)
    froot,fpow,对输入0不合理，修正在int128版本
    截断intt改善在int128版本，仅在此记录变化,仅更新在int128版本
12.(12-12)
    lucas存在问题，修复在i128版本,i128版本使用ai优化的小规模超越函数，速度远远超过此2^28版本
13.（12-17）
    仅在int128版本修复朴素除法bmask保护,添加截断fftmul
*/
