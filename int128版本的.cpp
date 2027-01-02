#include "integerb.h"
#include <cstring>
// ================= fast fixed-divisor division =================
// For a fixed positive divisor d we precompute inv = floor((2^128-1)/d) once.
// Then  q' = high128(n*inv)  satisfies  floor(n/d)-1 <= q' <= floor(n/d),
// so one conditional correction yields the exact quotient (Granlund-Montgomery).
static inline u128 ib_mulhi128(u128 a, u128 b)
{
	u128 a0 = (ull)a, a1 = (ull)(a >> 64), b0 = (ull)b, b1 = (ull)(b >> 64);
	u128 p0 = a0 * b0, p1 = a0 * b1, p2 = a1 * b0, p3 = a1 * b1;
	u128 mid = (p0 >> 64) + (ull)p1 + (ull)p2;
	return p3 + (p1 >> 64) + (p2 >> 64) + (mid >> 64);
}
static inline u128 ib_mullo128(u128 a, u128 b)
{
	u128 a0 = (ull)a, a1 = (ull)(a >> 64), b0 = (ull)b, b1 = (ull)(b >> 64);
	u128 p1 = a0 * b1, p2 = a1 * b0;
	return a0 * b0 + (((p1 + p2) & 0xFFFFFFFFFFFFFFFFULL) << 64);
}
// returns q = n/d, sets *rem = n%d  (d>0, n<2^128)
static inline u128 ib_divrem_preinv(u128 n, u128 d, u128 inv, u128* rem)
{
	u128 q = ib_mulhi128(n, inv);
	u128 r = n - ib_mullo128(q, d);
	if (r >= d) { r -= d; q++; }
	*rem = r;
	return q;
}
//这种注释详尽的小配件都是让ai写的
/* 读一个空白分隔的 token（语义同 std::cin >> s）：无长度上限、无额外拷贝、无静态状态。
   逐字符读，纯标准库；若追求极致可把 std::getc 换成 _getc_nolock / getc_unlocked。 */
static bool ib_read_token(std::string& s)
{
    s.clear();
    int ch = std::getc(stdin);
    while (ch==' '||ch=='\n'||ch=='\r'||ch=='\t'||ch=='\v'||ch=='\f')
        ch = std::getc(stdin);
    if (ch == EOF) return false;
    s.reserve(256);
    do { s.push_back((char)ch); ch = std::getc(stdin); }
    while (ch != EOF && ch!=' '&&ch!='\n'&&ch!='\r'&&ch!='\t'&&ch!='\v'&&ch!='\f');
    return true;
}

// ---- 小整数内存池实现（非线程安全）----
namespace
{
	constexpr int POOL_NCLS = 8;      // 1,2,4,...,128 个 int
	constexpr int POOL_MAXN = 120;    // 只池化 <=120 个 int 的请求
	constexpr int POOL_KEEP = 20;   // 每级最多缓存块数

	struct alignas(16) PoolHeader { PoolHeader* next; int cls; int pad; };

	PoolHeader* pool_head[POOL_NCLS] = {};
	int pool_cnt[POOL_NCLS] = {};

	inline int pool_class(std::size_t n, std::size_t& cap)
	{
		cap = 1; int cls = 0;
		while (cap < n && cls < POOL_NCLS - 1) { cap <<= 1; cls++; }
		return cls;
	}
}

ll* intpool_alloc::allocate(std::size_t n)
{
	if (!n) n = 1;
	std::size_t cap; int cls = pool_class(n, cap);
	if (n > (std::size_t)POOL_MAXN)
	{
		PoolHeader* h = (PoolHeader*)std::malloc(sizeof(PoolHeader) + n * sizeof(ll));
		if (!h) throw std::bad_alloc();
		h->cls = -1;
		return (ll*)(h + 1);
	}
	if (pool_head[cls])
	{
		PoolHeader* h = pool_head[cls];
		pool_head[cls] = h->next;
		pool_cnt[cls]--;
		return (ll*)(h + 1);
	}
	PoolHeader* h = (PoolHeader*)std::malloc(sizeof(PoolHeader) + cap * sizeof(ll));
	if (!h) throw std::bad_alloc();
	h->cls = cls;
	return (ll*)(h + 1);
}

void intpool_alloc::deallocate(ll* p, std::size_t n)
{
	if (!p) return;
	if (!n) n = 1;
	std::size_t cap; int cls = pool_class(n, cap);
	PoolHeader* h = (PoolHeader*)p - 1;
	if (n > (std::size_t)POOL_MAXN || h->cls != cls) { std::free(h); return; }
	if (pool_cnt[cls] >= POOL_KEEP) { std::free(h); return; }
	h->next = pool_head[cls];
	pool_head[cls] = h;
	pool_cnt[cls]++;
}

// ============ 全局表与常量定义 ============

std::vector<double> table(int f)
{
	std::vector<double> l; l.resize(lenmax * 2);
	l[0] = l[2] = 1;
	for (int len = 4; len <= lenmax; len <<= 1)
	{
		int l2 = len >> 1;
		double t = fftpi* f / l2, c0 = cos(t), s0 = sin(t);
		for (int i = l2, j = len; i < len; i += 2, j += 4)
		{
			double c = l[i], s = l[i + 1];
			l[j] = c;
			l[j + 1] = s;
			l[j + 2] = c * c0 - s * s0;
			l[j + 3] = c * s0 + c0 * s;
		}
	}
	for (int i = 0; i < l.size(); i += 4)
	{
		std::swap(l[i + 1], l[i + 2]);
	}
	return l;
}

std::vector<double> table1 = table(1), table3 = table(3);

std::vector<cd> unit = []() {
	std::vector<cd> l;
	for (int i = 0; i < log2lenmax+1; i++) {
		double t = -fftpi / (1 <<(i+1));
		l.push_back(cd(cos(t), sin(t)));
	}
	return l;
}();

cd tb[log2lenmax];
integer::view integer::lastview;
double* integer::lasty;
constexpr int nttmul_max_mlog2 = (14 < log2lenmax - 1) ? 14 : (log2lenmax - 1);
constexpr int fftpre_max = 1 << (nttmul_max_mlog2 + 2);
alignas(64) static double ib_fft_xbuf[fftpre_max];
alignas(64) static double ib_fft_ybuf[fftpre_max];
static void ib_fft_fill(const integer::view& a, int n, double* y)
{
    std::memset(y, 0, (size_t)n * sizeof(double));
    for (int i = 0; i < a.len; i++)
    {
        y[4 * i] = a.ptr[i] & Fmask;
        y[4 * i + 1] = (a.ptr[i] >> (2 * Flen)) & Fmask;
        y[4 * i + 2] = (a.ptr[i] >> Flen) & Fmask;
        y[4 * i + 3] = a.ptr[i] >> (3 * Flen);
    }
}
// ============ c2 的成员函数 ============

void c2::first(const c2& y)
{
	double u = r.a * y.r.a + i.a * y.i.a;
	double v = r.a * y.i.a + i.a * y.r.a;
	r.a = u, i.a = v;
	u = r.b * y.r.b - i.b * y.i.b;
	v = r.b * y.i.b + i.b * y.r.b;
	r.b = u, i.b = v;
}

void c2::second(const c2& y)
{
	constexpr cd w = cd(0.7071067811865475, -0.7071067811865475), w2 = cd(0.3535533905932738, -0.3535533905932738);
	cd u = cd(r.a, i.a), v = cd(r.b, -i.b);
	cd xa = (u + v) * 0.5, xb = (u - v) * w2; xb = cd(std::imag(xb), -std::real(xb));
	u = cd(y.r.a, y.i.a), v = cd(y.r.b, -y.i.b);
	cd ya = (u + v) * 0.5, yb = (u - v) * w2; yb = cd(std::imag(yb), -std::real(yb));
	u = xa * ya + xb * yb, v = (xa * yb + xb * ya) * conj(w); v = cd(-std::imag(v), std::real(v));
	r.a = std::real(u) + std::real(v);
	i.a = std::imag(u) + std::imag(v);
	r.b = std::real(u) - std::real(v);
	i.b = std::imag(v) - std::imag(u);
}

// ============ fft / ifft / middle ============

void fft(c2* x, int n)
{
	for (int len = n; len > 2; len >>= 1)
	{
		int fftlen = len << 1, l = len >> 2;
		c2* t1 = reinterpret_cast<c2*>(&table1[fftlen]);
		c2* t3 = reinterpret_cast<c2*>(&table3[fftlen]);
		for (int i = len; i <= n; i <<= 2)
		{
			int gap = i << 1;
			for (int p = i - len; p < n; p += gap)
			{
				for (int k = 0; k < l; k++)
				{
					int t = k + p;
					c2 a = x[t], b = x[t + l], c = x[t + 2 * l], d = x[t + 3 * l];
					c2 u = a - c, v = c2(b.i - d.i, d.r - b.r);
					x[t] = a + c, x[t + l] = b + d, x[t + 2 * l] = (u + v).mulconj(t1[k]), x[t + 3 * l] = (u - v).mulconj(t3[k]);
				}
			}
		}
	}
	for (int i = 2; i <= n; i <<= 2)
	{
		int gap = i << 1;
		for (int t = i - 2; t < n; t += gap)
		{
			c2 u = x[t], v = x[t + 1];
			x[t] = u + v, x[t + 1] = u - v;
			x[t + 1].bmulnegj();
		}
	}
	for (int i = 0; i < n; i++) { x[i].t(); }
}

//deepdeek harness完成的截断fft卷积映射
// Forward DIF FFT with block-level truncation.
// Only blocks intersecting the FFT outputs needed by middle(trunc) are processed.
static inline bool fft_need_overlap(int a, int b,
                                    int l1, int r1, int l2, int r2)
{
    if (a < r1 && l1 < b) return true;   // successful: stop immediately
    if (a < r2 && l2 < b) return true;
    return false;
}



void fft_trunc(c2* x, int n, int trunc)
{
    if (trunc < 0 || trunc >= n) { fft(x, n); return; }
    if (trunc == 0) return;

    // FFT outputs required by middle(trunc):
    //   [0, trunc) U [3*L-trunc, 2*L), L = largest power of two < trunc.
    int l1 = 0, r1 = trunc, l2 = 0, r2 = 0;
    if (trunc > 1)
    {
        int L = 1;
        while ((L << 1) < trunc) L <<= 1;
        l2 = 3 * L - trunc;
        r2 = 2 * L;
        if (l2 < 0) l2 = 0;
        if (r2 > n) r2 = n;
        if (l2 >= r2) l2 = r2 = 0;
    }
    // If the suffix overlaps/touches the prefix, make one disjoint prefix.
    if (l2 < r2 && l2 <= r1)
    {
        if (r2 > r1) r1 = r2;
        l2 = r2 = 0;
    }

    for (int len = n; len > 2; len >>= 1)
    {
        int fftlen = len << 1, l = len >> 2;
        c2* t1 = reinterpret_cast<c2*>(&table1[fftlen]);
        c2* t3 = reinterpret_cast<c2*>(&table3[fftlen]);
        for (int i = len; i <= n; i <<= 2)
        {
            int gap = i << 1;
            for (int p = i - len; p < n; p += gap)
            {
                // All l butterflies in this p block share the output range
                // [p, p+len); test the condition once, not l times.
                if (!fft_need_overlap(p, p + len, l1, r1, l2, r2)) continue;
                for (int k = 0; k < l; k++)
                {
                    int t = k + p;
                    c2 a = x[t], b = x[t + l], c = x[t + 2 * l], d = x[t + 3 * l];
                    c2 u = a - c, v = c2(b.i - d.i, d.r - b.r);
                    x[t] = a + c, x[t + l] = b + d, x[t + 2 * l] = (u + v).mulconj(t1[k]), x[t + 3 * l] = (u - v).mulconj(t3[k]);
                }
            }
        }
    }

    for (int i = 2; i <= n; i <<= 2)
    {
        int gap = i << 1;
        if (!fft_need_overlap(i - 2, n, l1, r1, l2, r2)) continue;
        for (int t = i - 2; t < n; t += gap)
        {
            c2 u = x[t], v = x[t + 1];
            x[t] = u + v, x[t + 1] = u - v;
            x[t + 1].bmulnegj();
        }
    }
    for (int i = l1; i < r1; i++) x[i].t();
    for (int i = l2; i < r2; i++) x[i].t();
}

void ifft(c2* x, int n)
{
	for (int i = 0; i < n; i++) { x[i].t(); }
	for (int i = 2; i <= n; i <<= 2)
	{
		int gap = i << 1;
		for (int t = i - 2; t < n; t += gap)
		{
			c2 u = x[t], v = x[t + 1]; v.bmulj();
			x[t] = u + v, x[t + 1] = u - v;
		}
	}
	for (int len = 4; len <= n; len <<= 1)
	{
		int fftlen = len << 1, l = len >> 2;
		c2* t1 = reinterpret_cast<c2*>(&table1[fftlen]);
		c2* t3 = reinterpret_cast<c2*>(&table3[fftlen]);
		for (int i = len; i <= n; i <<= 2)
		{
			int gap = i << 1;
			for (int p = i - len; p < n; p += gap)
			{
				for (int k = 0; k < l; k++)
				{
					int t = k + p;
					c2 c = x[t + 2 * l].mul(t1[k]), d = x[t + 3 * l].mul(t3[k]);
					c2 u = c + d, v = c2(d.i - c.i, c.r - d.r);
					x[t + 2 * l] = x[t] - u, x[t + 3 * l] = x[t + l] - v;
					x[t] = x[t] + u, x[t + l] = x[t + l] + v;
				}
			}
		}
	}
}


// ============ c2-level truncated inverse (Algorithm 3) ============
static inline c2 ifft_trunc_neg(const c2* tw, int j)
{
    c2 r = tw[j];
    r.i.a = -r.i.a;
    r.i.b = -r.i.b;
    return r;
}
// Algorithm 3: mixed-vector truncated inverse, all operations on c2.
// n = c2 length (complex length 2n), trunc = complex truncation (even).
static void ifft_truncate1_c2(c2* x, int n, int trunc, int off)
{
    if (trunc == (n << 1)) { ifft(x + off, n); return; }
    int half = n >> 1, N = n << 1;
    // n is c2 length; complex transform length is 2n, trunc is in complex positions.
    // trunc <= n is exactly intt_trunc's t <= len/2 branch; else is len/2 < t < len.
    if (trunc <= n)
    {
        for (int j = (trunc >> 1); j < half; j++)
            x[off + j] = (x[off + j] + x[off + j + half]).mul(0.5);
        ifft_truncate1_c2(x, half, trunc, off);
        for (int j = 0; j < (trunc >> 1); j++)
            x[off + j] = x[off + j].mul(2.0) - x[off + j + half];
    }
    else
    {
        ifft(x + off, half);
        const c2* tw = reinterpret_cast<const c2*>(&table1[N]);
        for (int j = ((trunc - n) >> 1); j < half; j++)
        {
            c2 d = x[off + j] - x[off + j + half];
            x[off + j] = x[off + j] + d;
            x[off + j + half] = d.mul(ifft_trunc_neg(tw, j));
        }
        ifft_truncate1_c2(x, half, trunc - n, off + half);
        for (int j = 0; j < ((trunc - n) >> 1); j++)
        {
            c2 t = x[off + j + half].mul(tw[j]);
            c2 a = x[off + j];
            x[off + j] = a + t;
            x[off + j + half] = a - t;
        }
    }
}
// Caller has already ensured positions >= 2t hold known high coefficients
// (zero for the zero-padded convolution); this wrapper zeroes the c2 tail,
// runs Algorithm 3, and restores IFFT42's 1/(2n) normalization.
void ifft_trunc(c2* x, int n, int t)
{
    if (t <= 0) return;
    if (t >= n) {
        ifft(x, n);
        double inv = 0.5 / n;
        for (int i = 0; i < n; i++) x[i] = x[i].mul(inv);
        return;
    }
    for (int i = t; i < n; i++) { x[i].r.a = x[i].r.b = x[i].i.a = x[i].i.b = 0.0; }
    ifft_truncate1_c2(x, n, t << 1, 0);
    double inv = 1.0 / (2.0 * n);
    for (int i = 0; i < t; i++) x[i] = x[i].mul(inv);
}

void middle(c2*xx, c2*yy, int n4, int trunc)
{
	// If trunc < 0, keep the old full-middle behavior.
	if (trunc < 0 || trunc > n4) trunc = n4;
	if (trunc == 0) return;
	// ifft_trunc only consumes c2 groups [0, trunc); the tail is cleared there.
	// Each middle pair owns two indices (s,e), so a pair is needed iff s < trunc.
	xx[0].first(yy[0]);
	if (trunc > 1) xx[1].second(yy[1]);
	int l = 0,m = n4<<1;
	while (!(m & 1)) { m >>= 1, l++; }
	int  lk=l -3;
	int index;
	auto next = [&index, &n4](int& k)->cd {
		int bit = n4, cnt = 0;
		while (k & bit) { k ^= bit, bit >>= 1, cnt++; }k ^= bit;
		index -= cnt; tb[index + 1] = tb[index] * unit[cnt];
		return tb[++index];
	};
	for (int len = 2; len < n4; len <<= 1, lk--)
	{
		int k = 1 << lk; index = 0, tb[0] = unit[l-1 - lk];
		c2 w(tb[0], next(k));
		for (int s = len, e = (len << 1) - 1;;)
		{
			if (s >= trunc) break;
			c2 w2 = w.mul(0.5);
			c2 u = xx[s], v = xx[e]; v.swapabconj();
			c2 xa = (u + v).mul(0.5), xb = (u - v).mul(w2); xb.mulj();
			u = yy[s], v = yy[e]; v.swapabconj();
			c2 ya = (u + v).mul(0.5), yb = (u - v).mul(w2); yb.mulj();
			u = xa.mul(ya) + xb.mul(yb), v = (xa.mul(yb) + xb.mul(ya)).mulconj(w); v.mulnegj();
			xx[s] = u + v, xx[e] = u - v; xx[e].swapabconj();
			if (--e > ++s)
			{
				cd t = next(k); w = c2(t, next(k));
			}
			else { break; }
		}
	}
}
// ============ integer 私有 static 辅助函数 ============
template <bool WantQ>
void integer::quotient(const view& a, const view& b, integer& now)
{
	int m = 1; ll t = b.ptr[b.len - 1];
	while ((t << m) < Base) { m++; }m -= 1;
	int m_5 = m + 5;
	u128 bb = ((u128)b.ptr[b.len - 1] << m_5) + (((u128)b.ptr[b.len - 2] << m) >> (Blen - 5));
	const u128 bbinv = (u128)(-1) / bb;   // reciprocal of the fixed divisor
	bool needcopy=now.num.data()!=a.ptr||now.num.size()!=a.len;
	now.num.reserve(a.len + 1);
	if(needcopy){now = a;}
	now.num.push_back(0); int ln;
	for (; (t = (ln = now.num.size()) - b.len - 1) > -1; now.num.pop_back())
	{
		u128 ibnum = ((((u128)now.num.back() << Blen) + now.num[ln - 2]) << m_5) + (((u128)now.num[ln - 3] << m) >> (Blen - 5));
		u128 ibrem;
		ll q = std::min((ll)ib_divrem_preinv(ibnum, bb, bbinv, &ibrem),Bmask);
		if (!q) { continue; }
		ll*start=now.num.data()+t;
		i128 k = 0;
		for (int i = 0; i < b.len; i++)
		{
			k +=(i128)start[i]-(i128)b.ptr[i] * q;
			start[i] = (ll)(k & Bmask), k >>= Blen;
		}
		start[b.len] += (ll)k;
		int top=b.len;
		while(top>-1&&start[top]==0){top--;}
		if(top>-1&&start[top]<0)
		{
			ll carry=0;
			for(int i=0;i<b.len;i++)
			{
				carry+=start[i]+b.ptr[i];
				start[i]=carry&Bmask;
				carry>>=Blen;
			}q--;
		}
		if constexpr (WantQ)
		{
			num[t] = q;
		}
	}
	while (now.num.back() == 0 && now.num.size() > 1) { now.num.pop_back(); }
}


void integer::div_short(ll*anum,int alen,const ll*bnum,int blen,integer&q,int qstart)
{
	int l=blen+1;
	u128 bb = ((u128)bnum[blen - 1] <<5) + (((u128)bnum[blen - 2]) >> (Blen - 5));
	const u128 bbinv = (u128)(-1) / bb;   // reciprocal of the fixed divisor
	for(int qindex=alen-blen-1;qindex>-1;qindex--)
	{
		u128 ibnum = ((((u128)anum[blen+qindex] << Blen) + anum[blen+qindex-1]) << 5) + (((u128)anum[blen+qindex-2]) >> (Blen - 5));
		u128 ibrem;
		ll q1 = std::min((ll)ib_divrem_preinv(ibnum, bb, bbinv, &ibrem), Bmask);
		if(!q1){continue;}
		ll*start=anum+qindex;
		i128 k=0;
		for(int i=0;i<blen;i++)
		{
			k+=(i128)start[i]-(i128)q1*bnum[i];
			start[i]=(ll)(k&Bmask);
			k>>=Blen;
		}
		start[blen]+=(ll)k;
		int top=blen;
		while(top>-1&&start[top]==0){top--;}
		if(top>-1&&start[top]<0)
		{
			ll carry=0;
			for(int i=0;i<blen;i++)
			{
				carry+=start[i]+bnum[i];
				start[i]=carry&Bmask;
				carry>>=Blen;
			}q1--;
			start[blen]=0;
		}
		q.num[qstart+qindex]=q1;
	}		
}

void integer::div_4n_2n(ll*anum,int alen,const ll*bnum,int blen,integer&q,int qstart)
{
	int qlen=alen-blen;
	if(qlen<15||blen<15){div_short(anum,alen,bnum,blen,q,qstart);return;}
	int qlen1=qlen>>1,alen1=blen+qlen1,ashift1=alen-alen1;
	div_3n_2n(anum+ashift1,alen1,bnum,blen,q,qstart+ashift1);
	alen-=qlen1;
	int j=alen;
	while(j>1&&anum[j-1]==0){j--;}
	if(j!=alen){alen=j+(anum[j-1]>=bnum[blen-1]);}
	div_3n_2n(anum,alen,bnum,blen,q,qstart);
}

bool integer::qlen_overflow(ll*anum,int alen,const ll*bnum,int blen,integer&q,int qstart)
{
	int i=blen-1,qlen=alen-blen;
	while(i>-1&&anum[i+qlen]==bnum[i]){i--;}
	if(i<0)
	{
		for(i=0;i<qlen;i++)
		{
			q.num[qstart+i]=Bmask;
		}
		return 1;
	}
	return 0;
}

void integer::div_3n_2n(ll*anum,int alen,const ll*bnum,int blen,integer&q,int qstart)
{
	int qlen=alen-blen;
	if(qlen<15||blen<15){div_short(anum,alen,bnum,blen,q,qstart);return;}
	int shift=blen-qlen;
	bool flag=qlen_overflow(anum+shift,alen-shift,bnum+shift,blen-shift,q,qstart);
	if(!flag){div_4n_2n(anum+shift,alen-shift,bnum+shift,blen-shift,q,qstart);}
	view qview(q.num.data(),qstart,qstart+qlen-1,1);
	integer prod=karamul(qview,view(bnum,0,(flag?blen:shift)-1,1));
	int cnt=0,s=abssub(anum,alen,prod.num.data(),prod.num.size());
	while(s<0)
	{
		s=-abssub(anum,alen,bnum,blen);
		if(cnt++>2){std::fputs("div_3n_2n ", stdout);exit(0);}
	}
	if(cnt){ll one=cnt; abssub(q.num.data()+qstart,qlen,&one,1);}
}
// ============ Fermat / NTT 相关私有函数 ============
template<bool add=1,bool sub=1>
/*
void integer::transform2_fermat(ll*a,ll*b,int m)
    {
        bool bm=b[m];
        if(a[m]&&bm)
        {
            for(int i=0;i<m;i++){a[i]=Bmask;}
            a[m]=b[m]=0;
            return;
        }
        ll kadd=0;
        bool ksub=0;
        for(int i=0;i<m;i++)
        {
            kadd+=a[i]+b[i];
            b[i]=a[i]-b[i]-ksub;
            a[i]=kadd&Bmask;
            kadd>>=Blen;
            ksub=b[i]<0;
            b[i]+=(ll)ksub<<Blen;
        }
        b[m]=a[m]-b[m]-ksub;
        if(kadd||bm||a[m])
        {
            int i=0;
            for(;i<m&&a[i]==0;i++);
            if(i!=m)
            {
                for(int j=0;j<i;j++){a[j]=Bmask;}
                a[i]--,a[m]=0;
            }
            else{a[m]=1;}
        }
        if(b[m]<0)
        {
            b[m]=0;
            int j=0;
            for(;j<m&&b[j]==Bmask;j++){b[j]=0;}
            b[j]++;
        }    
    }
	*/
 void integer::transform2_fermat(ll*a,ll*b,int m)
    {
        bool bm=b[m];
        if(a[m]&&bm)
        {
			if constexpr(add)
			{
            	for(int i=0;i<m;i++){a[i]=Bmask;}
				a[m]=0;
			}
			if constexpr(sub)
			{
				b[m]=0;
			}
            return;
        }
        ll kadd=0;
        bool ksub=0;
        for(int i=0;i<m;i++)
        {
			ll ai=a[i];
			if constexpr(add)
			{
				kadd+=ai+b[i];
				a[i]=kadd&Bmask;
				kadd>>=Blen;
			}
			if constexpr(sub)
			{
				b[i]=ai-b[i]-ksub;
				ksub=b[i]<0;
				b[i]+=(ll)ksub<<Blen;
			}
        }
		ll am=a[m];
        if(add&&(kadd||bm||am))
        {
            int i=0;
            for(;i<m&&a[i]==0;i++);
            if(i!=m)
            {
                for(int j=0;j<i;j++){a[j]=Bmask;}
                a[i]--,a[m]=0;
            }
            else{a[m]=1;}
        }
		b[m]=am-b[m]-ksub;
        if(sub&&b[m]<0)
        {
            b[m]=0;
            int j=0;
            for(;j<m&&b[j]==Bmask;j++){b[j]=0;}
            b[j]++;
        }    
    }
    void  integer::neg_fermat(ll*a,ll*out,int m)
    {
        if(a[m])
        {
            out[0]=1;
            for(int i=1;i<=m;i++){out[i]=0;}
            return;
        }
        ll k=2;
        for(int i=0;i<m;i++)
        {
            k+=Bmask-a[i];
            out[i]=k&Bmask;
            k>>=Blen;
        }
        out[m]=k;
        if(out[m]&&out[0])
        {
            out[m]=out[0]=0;
        }
    }
    void integer::mulBasepowmod_fermat(ll*a,int q,int r,int m,ll*tmp)
    {
        if(!r){if(q&1){neg_fermat(a,a,m);}return;}
        if(q&1)
        {
            neg_fermat(a,tmp,m);
        }
        else
        {
            for(int i=0;i<=m;i++){tmp[i]=a[i];}
        }
        int i=0;
        for(;i<r&&tmp[i+m-r]==0;i++){a[i]=0;}
        bool k=(i!=r);
        if(k)
        {
            a[i]=Base-tmp[i+m-r];i++;
            for(;i<r;i++){a[i]=Bmask-tmp[i+m-r];}
        }
        a[r]=tmp[0]-tmp[m]-k;
        k=a[r]<0;
        a[r]+=(ll)k<<Blen;i++;
        if(k)
        {
            for(;i<m&&tmp[i-r]==0;i++){a[i]=Bmask;}
            if(i==m)
            {
                a[m]=0;
                int j=0;
                for(;j<m&&a[j]==Bmask;j++){a[j]=0;}
                a[j]++;
                return;
            }
            a[i]=tmp[i-r]-1;i++;
        }
        for(;i<m;i++){a[i]=tmp[i-r];}
        a[i]=0;
    }
    void integer::mod_fermat(ll*in,ll*out,int m,int lb)
    {
        ll*a=in,*b=in+m;
        bool k=0;
        int i=0;
        for(;i<lb;i++)
        {
            out[i]=a[i]-b[i]-k;
            k=out[i]<0;
            out[i]+=(ll)k<<Blen;
        }
        if(k)
        {
            for(;i<m&&a[i]==0;i++){out[i]=Bmask;}
            if(i==m)
            {
                out[m]=0;
                int j=0;
                for(;j<m&&out[j]==Bmask;j++){out[j]=0;}
                out[j]++;
                return;
            }
            out[i]=a[i]-1;i++;
        }
        for(;i<m;i++){out[i]=a[i];}
        out[i]=0;
    }   
    void integer::ntt_dfs(ll*x,int mlog2,int lenlog2,ll*tmp)
    {
        int m=1<<mlog2,l=m+1;
        if(lenlog2==1){transform2_fermat(x,x+l,m);return;}
        int half=l<<(lenlog2-1);
        for(int k=0,end=1<<(lenlog2-1),curexp=0,expstep=1<<(1+mlog2-lenlog2);k<end;k++)
        {
            transform2_fermat(x,x+half,m);
            mulBasepowmod_fermat(x+half,curexp>>mlog2,curexp&(m-1),m,tmp);
            x+=l,curexp+=expstep;
        }
        ntt_dfs(x-half,mlog2,lenlog2-1,tmp);
        ntt_dfs(x,mlog2,lenlog2-1,tmp);
    }
    void  integer::intt_dfs(ll*x,int mlog2,int lenlog2,ll*tmp)
    {
		//if(!lenlog2){return;}
        int m=1<<mlog2,l=m+1;
        if(lenlog2==1){transform2_fermat(x,x+l,m);return;}
        int half=l<<(lenlog2-1);
        intt_dfs(x,mlog2,lenlog2-1,tmp);
        intt_dfs(x+half,mlog2,lenlog2-1,tmp);
        for(int k=0,end=1<<(lenlog2-1),curexp=m<<1,expstep=1<<(1+mlog2-lenlog2);k<end;k++)
        {
            mulBasepowmod_fermat(x+half,curexp>>mlog2,curexp&(m-1),m,tmp);
            transform2_fermat(x,x+half,m);
            x+=l,curexp-=expstep;
        }
    }
    void integer::invlen_fermat(ll*x,int mlog2,int lenlog2,int t,ll*tmp)
    {
        int m=1<<mlog2,l=m+1,n0=Blen-lenlog2,q1=2*m-1,r1=q1&(m-1);q1>>=mlog2;
        for(int i=0;i<t;i++,x+=l)
        {
            int m0=Blen-n0; ll mask=(1LL<<m0)-1;
            tmp[m+1]=x[m]>>m0;
            for(int j=m;j>0;j--)
            {
                ll high=mask&x[j],low=x[j-1]>>m0;
                tmp[j]=low|(high<<n0);
            }
            tmp[0]=(x[0]&mask)<<n0;
            mod_fermat(tmp,x,m,2);
            mulBasepowmod_fermat(x,q1,r1,m,tmp);
        }
    }
    ll* integer::mk(const view&a,int k,int m,int len)
    {
        int l=m+1;
        ll*x=new ll[len*(m+1)]();
        int i=0,j=0;
        for(;i+k<=a.len;i+=k,j+=l)
        {
            for(int t=0;t<k;t++)
            {
                x[j+t]=a.ptr[i+t];
            }
        }
        if(i!=a.len)
        {
            int k0=a.len-i;
            for(int t=0;t<k0;t++)
            {
                x[j+t]=a.ptr[i+t];
            }
        }
        return x;
    }
    cd integer::Wi(int i,int&index,int&ilog2,int mlog2)//w(i,8m)
    {
        if(!i){return 1;}
        if(!(i&(i-1)))
        {
            index=0;
            tb[0]=unit[mlog2-ilog2+1];
            ilog2++;
            return tb[0];
        }
        i--;
        int bit=1,cnt=0;
        while(i&bit){i^=bit,bit<<=1,cnt++;}i^=bit;
        index-=cnt;
        tb[index+1]=tb[index]*unit[mlog2-cnt+1];
        return tb[++index];
    }
    void integer::b15rrii(ll*l,int mlog2,c2*xx)
    {
        int m=1<<mlog2,m2=m>>1,index,ilog2=0;
        for(int j=0;j<m2;j++)
        {
            cd u=conj(Wi(4*j,index,ilog2,mlog2))*cd(l[j]&Fmask,l[j+m2]&Fmask);
			cd v=conj(Wi(4*j+1,index,ilog2,mlog2))*cd((l[j]>>Flen)&Fmask,(l[j+m2]>>Flen)&Fmask);
			xx[2*j]=c2(u,v);
			u=conj(Wi(4*j+2,index,ilog2,mlog2))*cd((l[j]>>(Flen*2))&Fmask,(l[j+m2]>>(Flen*2))&Fmask);
			v=conj(Wi(4*j+3,index,ilog2,mlog2))*cd(l[j]>>(Flen*3),l[j+m2]>>(Flen*3));
			xx[2*j+1]=c2(u,v);
        }
    }


double* integer::b15rrii(const view& a, int n)
{
        double* y = new double[n]();
        for (int i = 0; i < a.len; i++)
        {
                y[4 * i] = a.ptr[i] & Fmask;
                y[4 * i + 1] = (a.ptr[i] >> (2 * Flen)) & Fmask;
                y[4 * i + 2] = (a.ptr[i] >> Flen) & Fmask;
                y[4 * i + 3] = a.ptr[i] >> (3 * Flen);
        }
        return y;
}
// ============ integer 构造 / 赋值 / 字符串转换 / 基础工具 ============

integer::integer(integer&& other) noexcept : sign(other.sign), num(std::move(other.num)) {}

integer::integer(const integer& other) : sign(other.sign), num(other.num) {}

integer& integer::operator=(integer&& other) noexcept
{
	sign = other.sign;
	num = std::move(other.num);
	return *this;
}

integer& integer::operator=(const integer& other)
{
	sign = other.sign;
	num = other.num;
	return *this;
}

integer::integer(const view& v)
{
	num.assign(v.ptr, v.ptr + v.len);
	sign = v.sign;
}

integer::integer(int n)
{
	if (n < 0) { n = -n; sign = -1; }
	num.push_back(n & Bmask);
}

integer::integer(ll n)
{
	if (n < 0) { n = -n; sign = -1; }
	do
	{
		num.push_back(n & Bmask);
		n >>= Blen;
	} while (n);
}

integer::integer(i128 n)
{
	if (n < 0) { n = -n; sign = -1; }
	do
	{
		num.push_back(n & Bmask);
		n >>= Blen;
	} while (n);
}

void integer::get()
{
	std::string s;
	ib_read_token(s);
	*this = integer(s);
}

integer::integer(const std::string& s)
{
	int i = s.size() - 18;
	for (; i > 0; i -= 18)
	{
		ll a = s[i] - 48;
		for (int j = 1; j < 18; j++)
		{
			a *= 10;
			a += s[i + j] - 48;
		}
		num.push_back(a);
	}
	i += 18;
	ll a = 0;
	int j = 0;
	if (s[0] == '-') { j = 1; sign = -1; }
	for (; j < i; j++)
	{
		a *= 10;
		a += s[j] - 48;
	}
	if (a || num.empty()) { num.push_back(a); }
	e18tob60();
}

void integer::e18tob60()
{
	while(num.size()>1&&num.back()==0){num.pop_back();}
	int n = 1; while (n < num.size()) { n <<= 1; }
	num.resize(n);
	integer h; h.num.push_back(e18);
	for (int len = 1; len < n;)
	{
		int len2 = len << 1;
		trycatch();
		for (int i = 0; i < n; i += len2)
		{
			view high(num.data() + i, len, len2 - 1, 1);
			view low(num.data() + i, 0, len - 1, 1);
			integer tmp = karamul(high, h);
			tmp = addorsub(tmp.num.data(), tmp.num.size(), 1, low.ptr, low.len, 1, 1);
			int j = 0;
			for (; j < tmp.num.size(); j++)
			{
				num[i + j] = tmp.num[j];
			}
			for (; j < len2; j++) { num[i + j] = 0; }
		}
		endcatch();
		len = len2;
		if (len < n) { h = h * h; }
		else { break; }
	}
	while (num.back() == 0 && num.size() > 1) { num.pop_back(); }
}

i128 integer::toi128()const
{
        int ln = num.size();
        if (ln > 2) { std::fputs("toi128", stdout); exit(0); }
        i128 a = num.back();
        if (ln > 1) { a = (a << Blen) + num[0]; }
        return sign *a;
}

double integer::getlog()const
{
	int l = num.size();
	return l == 1 ? log((double)num[0]) : log((double)num.back() * Base + (double)num[l - 2]) + (l - 2) * logBase;
};

std::string integer::tostring(int m,int floatbe18)const
{
	if (m < 1) { m = num.size() << 2; }
	std::string s;
	if (sign != 1) { s.push_back('-'); }
	if (num.back()) {
		integer E18; E18.num.push_back(e18);
		int l = num.size(), n = 0; integer tmp;
		if (l > m)
		{
			n = (l - m) * (logBase / log(e18)) - 1;
		}
		if (n < 1)
		{
			n = 0;
			tmp = *this;
		}
		else { 
			tmp = *this / shiftpow(E18, n, num.size(), l); 
		}
		if (tmp.absbigger(E18, 1))
		{
			std::vector<integer>p; p.push_back(E18);
			int t = 2;
			while (tmp.absbigger(p.back(), 0) && p.back().num.size() * 2 - 1 <= tmp.num.size())
			{
				t <<= 1; p.push_back(p.back() * p.back());
			}
			if (p.back().absbigger(tmp, 0)) { p.pop_back(); t /= 2; }
			tmp.num.resize(t);
			for (int len = t; len > 1;)
			{
				int len2 = len >> 1;
				for (int i = 0; i < t; i += len2)
				{
					view a(tmp.num.data() + i, 0, len - 1, 1);
					integer r, q = divide(a, p.back(), r);
					int j = 0;
					for (; j < r.num.size(); j++)
					{
						tmp.num[i + j] = r.num[j];
					}
					for (; j < len2; j++) { tmp.num[i + j] = 0; }
					j = 0, i += len2;
					for (; j < q.num.size(); j++)
					{
						tmp.num[i + j] = q.num[j];
					}
					for (; j < len2; j++) { tmp.num[i + j] = 0; }
				}
				len = len2;
				if (len > 1) { p.pop_back(); }
				else { break; }
			}
			while (tmp.num.back() == 0) { tmp.num.pop_back(); }
		}
		s.reserve(tmp.num.size() * 8 + 20);
		int cnt = 0;ull a[18];
		a[17] = tmp.num.back();
		for (int j = 17; j > 0; j--)
		{
			a[j - 1] = a[j] / 10;
		}
		for (; cnt < 17 && a[cnt] == 0; cnt++);
		if (n||floatbe18) {
			s.push_back('0' + (a[cnt++] % 10));
			s.push_back('.');
		}
		for (int j = cnt; j < 18; j++)
		{
			s.push_back('0' + (a[j] % 10));
		}
		for (int i = 1; i < tmp.num.size(); i++)
		{
			a[17] = tmp.num[tmp.num.size() - 1 - i];
			for (int j = 17; j > 0; j--)
			{
				a[j - 1] = a[j] / 10;
			}
			for (int j = 0; j < 18; j++)
			{
				s.push_back('0' + (a[j] % 10));
			}
		}
		if (n||floatbe18)
		{
			s.push_back('e');
			s += std::to_string(((int)tmp.num.size() + n+floatbe18) * 18 - cnt);
		}
	}
	else {
		s.push_back('0');
	}
	return s;
}

void integer::print(bool stdendl, int m)const
{
	std::fputs(tostring(m).c_str(), stdout);
	if (stdendl) { std::fputc('\n', stdout); }
	else { std::fputc(' ', stdout); }
}

bool integer::absbigger(const view& that, bool equal) const
{
	int n = num.size();
	if (n == that.len)
	{
		int i = n - 1;
		for (; i > -1 && num[i] == that.ptr[i]; i--);
		if (i == -1) { return equal; }
		return num[i] > that.ptr[i];
	}
	return n > that.len;
}

integer integer::operator-()const
{
	integer a = *this; a.sign = -sign;
	return a;
}

void integer::shiftadd(const view& b, int i)
{
	if(b.len+i>num.size()){std::fputs("shiftadd", stdout);exit(0);}
	int lb = b.len;
	ll k = 0;
	for (int j = 0; j < lb; j++)
	{
		k+=num[j+i]+b.ptr[j];
		num[j+i]=k&Bmask;
		k>>=Blen;
	}
	if (k) { for (int j = i + lb; j < num.size() && ++num[j] == Base; j++) { num[j] = 0; } }
}
// ============ integer 加减乘除运算符 + abssub / addorsub / div_native / multiply ============

integer integer::operator+(const integer& that)const
{
	return addorsub(num.data(), num.size(), sign, that.num.data(), that.num.size(), that.sign, 1);
}

integer integer::operator-(const integer& that)const
{
	return addorsub(num.data(), num.size(), sign, that.num.data(), that.num.size(), that.sign, 0);
}

integer integer::operator*(const integer& that)const
{
	return karamul(*this, that);
}

integer integer::operator/(const integer& that)const
{
	int la = (int)num.size(), lb = (int)that.num.size();
	int ql = la - lb + 1;
	if (ql >= 28 && 10 * ql < 7 * lb && lb > ql + 2)
	{
		view av(*this), bv(that);
		av.sign = bv.sign = 1;
		integer q = shortquotient(av, bv);
		q.sign = sign * that.sign;
		return q;
	}
	if (la >= lb && lb > 20)
	{
		float f = (float)la / lb;
		int qlen = la - lb;
		if ((f < 2.6f && qlen >= 1024) || (f >= 2.6f && qlen > 80))
		{
			integer r;
			return div_newton(*this, that, r, 1);
		}
	}
	integer r;
	return divide(*this, that, r);
}

integer integer::operator%(const integer& that)const
{
	integer r;
	divide(*this, that, r,0);
	return r;
}

void integer::operator%=(const integer& that)
{
	divide(*this, that, *this,0);
}

template <bool WantQ>
integer integer::div_native(const view& a, const view& b, integer& r)
{
	if (!b.ptr[b.len - 1]) { std::fputs("integerdiv0", stdout); exit(0); }
	if(a.len<b.len){r=a;return 0;}
	integer c;
	if constexpr (WantQ)
	{
		c.num.resize(std::max(a.len - b.len + 1, 1));
		c.sign = a.sign * b.sign;
	}
	if (b.len == 1)
	{
		u128 n = (u128)b.ptr[0], now = 0;
		const u128 ninv = (u128)(-1) / n;
		for (int i = a.len - 1; i > -1; i--)
		{
			now = (now << Blen) + (u128)a.ptr[i];
			u128 rem;
			u128 q = ib_divrem_preinv(now, n, ninv, &rem);
			if constexpr (WantQ)
			{
				c.num[i] = (ll)q;
			}
			now = rem;
		}
		r.num.resize(1),r.num[0]= (ll)now;
	}
	else
	{
		c.quotient<WantQ>(a, b, r);
	}
	while (c.num.size() > 1 && c.num.back() == 0) { c.num.pop_back(); }
	r.sign = a.sign;
	return c;
}

integer integer::addorsub(const ll* a, int la, int asign, const ll* b, int lb, int bsign, bool add)
{
	int change = 1;
	if (la < lb) { std::swap(a, b); std::swap(la, lb); std::swap(asign, bsign); change = -1; }
	bool k = 0; int j;
	integer result;
	const bool absadd = (asign == bsign) == add;
	result.num.reserve(la + absadd);
	result.num.assign(a, a + la);
	result.sign = asign;
	if (absadd)
	{
		result.num.push_back(0);
		result.shiftadd(view(b,0,lb-1,1),0);
		if(!result.num.back()){result.num.pop_back();}
	}
	else
	{
		if(abssub(result.num.data(), result.num.size(), b, lb)<0){result.sign*=-1;}
		while (result.num.back() == 0 && result.num.size() > 1) { result.num.pop_back(); }
	}
	if (!add) { result.sign *= change; }
	return result;
}

int integer::abssub(ll* a, int la, const ll* b, int lb,int bshift)//a-(b<<bshift)
{
	if (la < lb+bshift) { std::fputs("abssub", stdout); exit(0); }
	for (int i = 0; i < lb; i++)
	{
		a[i+bshift] -= b[i];
	}
	while (a[la - 1] == 0 && la > 1) { la--; }
	if(a[la-1]==0){return 0;}
	int s; bool k = 0;
	if (a[la - 1] < 0)
	{
		s = -1;
		for (int i = 0; i < la; i++)
		{
			a[i] = -a[i] - k;
			k = a[i] < 0;
			a[i] += (ll)k << Blen;
		}
	}
	else
	{
		int i = bshift; s = 1;
		for (int end=std::min(la,lb+bshift); i <end; i++)
		{
			a[i] -= k;
			k = a[i] < 0;
			a[i] += (ll)k << Blen;
		}
		for (; i < la && k; i++)
		{
			a[i] -= k;
			k = a[i] < 0;
			a[i] += (ll)k << Blen;
		}
	}
	return s;
}

integer integer::multiply(const ll* a, int la, const ll* b, int lb, int sign,int i,int iend)
{
	if ((la + a[0] < 2) || (lb + b[0] < 2)) { return 0; }
	int l = la+lb-1;
	integer c;
	c.sign = sign;
	c.num.resize(l + 1);
	if(l>3&&a==b&&la==lb){square(a,la,c,i,iend);return c;}
	u128 k = 0;
	int n = la - 1, m = lb - 1;
	for (int end=std::min(m,iend); i < end; i++)
	{
		int j = i;
		for (; j > 3; j -= 4)
		{
			k += dot4(a+i-j,b+j);
		}
		for (; j > -1; j--)
		{
			k += (u128)a[i - j] * b[j];
		}
		c.num[i]+= (ll)(k & Bmask);
		k >>= Blen;
	}
	for (int end=std::min(n,iend); i < end; i++)
	{
		int j = m;
		for (; j > 3; j -= 4)
		{
			k += dot4(a+i-j,b+j);
		}
		for (; j > -1; j--)
		{
			k += (u128)a[i - j] * b[j];
		}
		c.num[i]+= (ll)(k & Bmask);
		k >>= Blen;
	}
	for (int end=std::min(l,iend); i < end; i++)
	{
		int j = m;
		for (; j > i - n + 3; j -= 4)
		{
			k += dot4(a+i-j,b+j);
		}
		for (; j > i - n - 1; j--)
		{
			k += (u128)a[i - j] * b[j];
		}
		c.num[i]+= (ll)(k & Bmask);
		k >>= Blen;
	}
	if (k) { c.num[l] = (ll)k; }
	else { c.num.pop_back(); }
	return c;
}
void integer::square(const ll* a, int la, integer& c, int i, int iend)
{
    u128 k = 0;int icopy=i;
    for(int end = std::min(la-1, iend); i < end; i++)
    {
        int j = 0, i2 = (i>>1)+(i&1);
        for(; j + 3 < i2; j += 4)
        {
            k+= dot4(a+j,a+i-j)<<1;
        }
        for(; j < i2; j++)
        {
            k += ((u128)a[i-j] * a[j]) << 1;
        }
        c.num[i] = (ll)(k & Bmask);
        k >>= Blen;
    }
    int l = (la<<1) - 1;
    for(int end = std::min(l, iend); i < end; i++)
    {
        int j = i - la + 1, i2  = (i>>1)+(i&1);
        for(; j + 3 < i2; j += 4)
        {
            k+= dot4(a+j,a+i-j)<<1;
        }
        for(; j < i2; j++)
        {
            k += ((u128)a[i-j] * a[j]) << 1;
        }
        c.num[i] = (ll)(k & Bmask);
        k >>= Blen;
    }
    c.num[l] = (ll)k;
	k=0,i=icopy-(icopy&1);
    for(int j=i>>1,end=std::min(l,iend);i<end;j++,i+=2)
	{
		k+=c.num[i]+(u128)a[j]*a[j];
		c.num[i]=k&Bmask;
		k=c.num[i+1]+(k>>Blen);
		c.num[i+1]=(ll)(k&Bmask);
		k>>=Blen;
	}
	if(!c.num.back()){c.num.pop_back();}
}
// ============ 乘法核心：karamul / shiftmul / ceil2pow / fftmul ============
integer integer::karamul(view  a, view b,int i,int iend)
{
    bool change=a.len < b.len;
	if (change) { std::swap(a, b); }
	bool canfft=a.len + b.len <lenmaxdiv4;
	if (b.len < 180 || (b.len < 200 &&((!canfft)||a.len * b.len < 40000))) { return multiply(a.ptr, a.len, b.ptr, b.len, a.sign * b.sign,i,iend); }
	if (canfft) {if (change) { std::swap(a, b); }return fftmul(a, b); }
	if(b.len>lenmaxdiv4*0.76){return nttmul(a,b);}
	int n = (a.len + 1) / 2;
	integer ans;
	if (b.len <= n*1.3)
	{
		int la=lenmaxdiv4-1-b.len;
		int k=a.len/la+(bool)(a.len%la);
		la=a.len/k+bool(a.len%k);
        view lv=lastview;double*ly=lasty;
		trycatch();
		ans.num.resize(a.len+b.len);
		for(int i=0;i<a.len;i+=la)
		{
			view anow(a.ptr,i,std::min(i+la,a.len)-1,1);
			ans.shiftadd(fftmul(anow,b),i);
		}	
		endcatch();
        lastview=lv,lasty=ly;
	}
	else
	{
        int state=lastview.sign;
        lastview.sign=-1;
		view b1(b.ptr, n, b.len - 1, 1);
		view b0(b.ptr, 0, n - 1, 1);
		view a1(a.ptr, n, a.len - 1, 1);
		view a0(a.ptr, 0, n - 1, 1);
		integer c1 = karamul(a1, b1);
		ans=karamul(a0, b0);
		integer tmp=addorsub(a0.ptr, a0.len, 1, a1.ptr, a1.len, 1, 1);
		tmp = karamul(tmp,a.ptr==b.ptr&&a.len==b.len?tmp:addorsub(b0.ptr, b0.len, 1, b1.ptr, b1.len, 1, 1));
		abssub(tmp.num.data(), tmp.num.size(), ans.num.data(),ans.num.size());
		abssub(tmp.num.data(), tmp.num.size(), c1.num.data(), c1.num.size());
		while (tmp.num.back() == 0 && tmp.num.size() > 1) { tmp.num.pop_back(); }
		ans.num.resize(a.len + b.len);
		ans.shiftadd(tmp, n);
		ans.shiftadd(c1, 2 * n);
        lastview.sign=state;
	}
	while (ans.num.size() > 1 && ans.num.back() == 0) ans.num.pop_back();
	ans.sign = a.sign * b.sign;
	return ans;
}

integer integer::shiftmul(const view& a, const view& b, int need, int& offset)
{
	if (need < 1) { std::fputs("shiftmul", stdout); exit(0); }
	int b1 = std::max(0, a.len - need);
	int b2 = std::max(0, b.len - need);
	offset += b1 + b2;
	view aview(a, b1), bview(b, b2);
	return karamul(aview, bview,std::max(0,aview.len+bview.len-need-3));
}
void integer::trycatch()
{
    lastview.sign=0;
}
void integer::endcatch()
{
    if(lastview.sign>0){delete[]lasty;}
    lastview.sign=-1;
}

integer integer::sqrtsmall(const integer::view&n,integer&res,bool needres)
{
    int ln=n.len;
	if(n.ptr[ln-1]==0){res=0;return  res;}
    if(ln==1)
    {
		ll a=sqrt((double)n.ptr[0]),b;
		a=(a+n.ptr[0]/a)/2;
		while((b=n.ptr[0]-a*a)<0){a--;}
		if(needres){res=b;}
		return a;
    }
	double guess=(double)n.ptr[n.len-1]*Base+n.ptr[n.len-2];
	if(ln==3){guess*=Base;}
	integer a=(i128)(sqrt(guess)*(1+1e-7));
	if(a.sign<0){a=n;a.div2pow(1);}//实际不会出现
	while(1)
	{
		integer b=a+div_native<1>(n,a,res);
		b.div2pow(1);
		if(a.absbigger(b,0)){a=std::move(b);}
		else{break;}
	}
	if(needres)
	{
		res=n;
		integer  prod=a*a;
		abssub(res.num.data(),res.num.size(),prod.num.data(),prod.num.size());
		while(res.num.size()>1&&res.num.back()==0){res.num.pop_back();}
	}
	return a;
}

integer integer::sqrtdc(const integer::view&n,integer&res,bool needres)
//T=a2*b^2+a1*b+a0
//s1^2+r1=a3
//r=(r1*b+a1)-2*s1*q
//s=s1*b+q
//s^2=a2*b^2+a1*b-b*r+q^2
//u=T-(s+1)^2=a0+(r-2*s1)b-(q+1)^2,而r<2*s1,<0
//v=T-(s-1)^2=a0+(r+2*s1)b-(q-1)^2,而归一化2*s1>b,q<b故>0
//当完全平方,假设s偏大1,T-s^2=1-2*s<a0+b*r-q^2,矛盾
{
    int ns=n.len;
    if(ns<4){return sqrtsmall(n,res,1);}
    int h=ns/4;
    integer s1=sqrtdc(integer::view(n.ptr,h*2,ns-1,1),res,1);
	if(!res.num.back()){res=integer::view(n.ptr,h,h*2-1,1);}
	else
	{
		res=res.shift(h);
		for(int i=0;i<h;i++){res.num[i]=n.ptr[h+i];}
	}
    integer q=integer::divide(res,s1+s1,res);
    s1=s1.shift(h)+q;
    if(needres){
        if(!res.num.back()){res=integer::view(n.ptr,0,h-1,1);}
		else
		{
			res=res.shift(h);
			for(int i=0;i<h;i++){res.num[i]=n.ptr[i];}
		}
        res=res-q*q;
        if(res.num.back()&&res.sign<0)
        {
            res=res+(s1+s1);
            res.addsmall(-1);
            s1.addsmall(-1);
        }
    }
    return s1;
}

integer integer::isqrt(bool floor) const
{
    integer res;
    if(num.size()<4){return sqrtsmall(*this,res,0);}
	int m=0;
	while ((num.back() << m) < Base / 4){m +=2;}
	integer tmp;
	tmp.num.reserve(num.size()+1);
	tmp.num=num;
	tmp.mul2pow(m);
	tmp=sqrtdc(tmp,res,floor&&(m==0));
	tmp.div2pow(m/2);
	if(m&&floor&&(tmp*tmp).absbigger(*this,0)){tmp.addsmall(-1);}
    return tmp;
}

// Select k from the eps<0.05 scan for each c2 FFT length.
// The alignment block is n4/k c2 groups (equivalently float_len/(4*k) real samples).
// For fft lengths outside the scanned set, keep the full path.
static int fft_align_k_for_len(int n4)
{
    switch (n4)
    {
    case 256:   return 64;
    case 512:   return 128;
    case 1024:  return 256;
    case 2048:  return 512;
    case 4096:  return 256;
    case 8192:  return 128;
    case 16384: return 64;
    case 32768: return 32;
    case 65536: return 8;
    default:    return 1;
    }
}

static int fft_align_truncgroups_by_len(int sum, int n4)
{
    int k = fft_align_k_for_len(n4);
    if (k < 1) k = 1;
    int block = n4 / k;
    if (block < 1) block = 1;
    long long t = ((long long)sum + block - 1) / block * block;
    if (t > n4) t = n4;
    return (int)t;
}

integer integer::fftmul(const view&a,const view&b)
{
    int m = (a.len+b.len+1) << 2, n = 256, lastfftlenlog2 = 8;
        while (n < m) { n <<= 1; lastfftlenlog2++; }
        if (n > lenmax || n < 0) { std::fputs("fftmul", stdout); exit(0); }
        int n4 = n >> 2;
        // Align to n4/k using the safe k selected for this FFT length.
        int truncgroups = fft_align_truncgroups_by_len(a.len + b.len, n4);

        // lastview.sign packs (lastfftlenlog2 << 22) + truncgroups.
        int cached_trunc = -1, cached_lastfftlenlog2 = -1;
        if (lastview.sign > 0)
        {
            cached_trunc = lastview.sign & ((1 << 22) - 1);
            cached_lastfftlenlog2 = lastview.sign >> 22;
        }
        const bool same = a.ptr == b.ptr && a.len == b.len;
        const bool uselast =
            lastview.sign > 0 &&
            b.ptr == lastview.ptr && b.len == lastview.len &&
            cached_lastfftlenlog2 == lastfftlenlog2 &&
            (cached_trunc / 2 < truncgroups && truncgroups <= cached_trunc);
        const bool cache_now = (lastview.sign == 0);
        const bool use_pre = (n <= fftpre_max);
        double* y0;
        double* x0;
        if (!use_pre || (cache_now && same)) { x0 = b15rrii(a, n); }
        else { x0 = ib_fft_xbuf; ib_fft_fill(a, n, x0); }
        c2* xx = reinterpret_cast<c2*>(&x0[0]), * yy;
        fft_trunc(xx, n4, truncgroups);
        if (same) { y0 = x0, yy = xx; }
        else if (uselast) { y0 = lasty, yy = reinterpret_cast<c2*>(&y0[0]); }
        else {
            if (!use_pre || cache_now) { y0 = b15rrii(b, n); }
            else { y0 = ib_fft_ybuf; ib_fft_fill(b, n, y0); }
            yy = reinterpret_cast<c2*>(&y0[0]); fft_trunc(yy, n4, truncgroups);
        }
        middle(xx, yy, n4, truncgroups);
    if(lastview.sign==0){lastview=b;lastview.sign=(lastfftlenlog2 << 22) + truncgroups;lasty=y0;}
        else if (!same&&!uselast) {
            if (!use_pre) { delete[]y0; }
        }
        ifft_trunc(xx, n4, truncgroups);
        integer c;
        c.num.reserve(m=a.len + b.len + 1);
        c.sign = a.sign * b.sign;
        ll k = 0;
        for (int i = 0; i < m && i < truncgroups; i++)
        {
                ll t = (ll)(xx[i].r.a + 0.5) + k;
                ll pre = t & Fmask;
                k = t >> Flen;
                t = (ll)(xx[i].i.a + 0.5) + k;
                ll pre1 = t & Fmask;
                k = t >> Flen;
                t = (ll)(xx[i].r.b + 0.5) + k;
                ll pre2 = t & Fmask;
                k = t >> Flen;
                t = (ll)(xx[i].i.b + 0.5) + k;
                k = t >> Flen;
                c.num.push_back(pre + (pre1 << Flen) + (pre2 << (2 * Flen)) + ((t & Fmask) << (3 * Flen)));
        }
        if (!use_pre && !(same && cache_now)) delete[]x0;
        while (c.num.size() > 1 && c.num.back() == 0) c.num.pop_back();
        return c;
}
// ============================================================================
// 优化版 intt_trunc + nttmul（这是智谱从flint的截断ifft映射的）
//
// 优化思路：
//   nttmul 的点乘是逐点值进行的，而乘积的多项式系数只有前
//       t = ceil((a.len+b.len)/k)   （k = m/2-1，每个变换元素打包的 limb 数）
//   个元素非零，高位系数恒为 0。因此：
//     1) 点乘只算前 t 个点值（原来算 len 个）；
//     2) 逆变换改用 intt_trunc（原来 intt_dfs），只还原前 t 个系数；
//     3) invlen_fermat 只处理前 t 个元素；
//     4) 重组循环只遍历前 t 个元素。
// ----------------------------------------------------------------------------
void integer::intt_trunc(ll*x, int mlog2, int lenlog2, int t, ll*tmp)
{
	if(!lenlog2 || t<=0){return;}
	int m=1<<mlog2,l=m+1;
	int len=1<<lenlog2,n=len>>1;
	if(t==len){intt_dfs(x,mlog2,lenlog2,tmp);return;}
	if(t<=n)
	{
		// ① 把后半的已知系数折进前半：u <- (u+v)/2 = n*b_i
		ll*u=x+t*l,*v=u+n*l;
		for(int i=t;i<n;i++)
		{
			transform2_fermat<1,0>(u,v,m);
			invlen_fermat(u,mlog2,1,1,tmp);
			u+=l,v+=l;
		}
		// ② 前半递归（长度 n，根 w^2）-> n*b_i
		intt_trunc(x,mlog2,lenlog2-1,t,tmp);
		// ③ 用未动过的 v = len*a_{n+i} 反解：u <- 2u-v = len*a_i
		u=x,v=x+n*l;
		for(int i=0;i<t;i++)
		{
			transform2_fermat<0,1>(u,v,m);   // v = u-v = d
			transform2_fermat<1,0>(u,v,m); // u = u+d = 2u-v
			u+=l,v+=l;
		}
	}
	else
	{
		// ① 前半是 b 的完整变换 -> 完整逆变换 -> n*b_i
		intt_dfs(x,mlog2,lenlog2-1,tmp);
		// ② 补全后半混合向量：d=u-v；v <- w^i*d = n*c_i；u <- u+d = len*a_i
		ll*v=x+t*l,*u=v-n*l;
		for(int i=t-n,expstep=1<<(1+mlog2-lenlog2),curexp=expstep*i;i<n;i++)
		{
			transform2_fermat<0,1>(u,v,m);        // v = u-v = d
			mulBasepowmod_fermat(v,0,curexp,m,tmp); // v = w^i*d（q=0）
			// 注：mulBasepowmod 在 q=0 时会把入口 v(=d) 复制到 tmp 并保留
			transform2_fermat<1,0>(u,tmp,m);      // u = u+d = len*a_i
			curexp+=expstep,u+=l,v+=l;
		}
		// ③ 后半递归（混合向量，截断 t-n）
		intt_trunc(x+n*l,mlog2,lenlog2-1,t-n,tmp);
		// ④ 标准逆蝶形 (n*b_i, n*c_i) -> (len*a_i, len*a_{n+i})
		u=x,v=x+n*l;
		for(int i=0,curexp=m<<1,expstep=1<<(1+mlog2-lenlog2);i<t-n;i++)
		{
			mulBasepowmod_fermat(v,curexp>>mlog2,curexp&(m-1),m,tmp);
			transform2_fermat(u,v,m);
			curexp-=expstep,u+=l,v+=l;
		}
	}
}
 
// ----------------------------------------------------------------------------
// 优化版 nttmul：点乘只算前 t 个点值，逆变换用 intt_trunc
// ----------------------------------------------------------------------------
integer integer::nttmul(const view&a,const view&b)
{
	int l=a.len+b.len;
	if(l>>26){std::fputs("nttmul reject", stdout);exit(0);}
	int mlog2=nttmul_max_mlog2,m=1<<mlog2,lenlog2=1;
	while(m>=l&&m>8){m>>=1;mlog2--;}
	int k=(m>>1)-1;
	while(l>(k<<lenlog2))
	{
		lenlog2++;
	}
	int len=1<<lenlog2;
	if(mlog2+1<lenlog2){std::fputs("nttmul need bigger log2lenmax", stdout);exit(0);}
	const bool same=a.ptr==b.ptr&&a.len==b.len;
	ll*x=mk(a,k,m,len),*y;
	ll*tmp=new ll[m+2];
	ntt_dfs(x,mlog2,lenlog2,tmp);
	if(same){y=x;}
	else{y=mk(b,k,m,len);ntt_dfs(y,mlog2,lenlog2,tmp);}
	int t=std::min((l+k-1)/k,len);
	// 点乘只算前 t 个点值（原为 len 个）
	for(int i=0,gap=m+1,end=gap*t;i<end;i+=gap)
	{
		mul_mod_basemadd1core(x,y,i,mlog2);
	}
	// intt_trunc 假定 a_j=0 (j>=t)：把 [t,len) 的点值清零
	for(int i=(m+1)*t;i<(m+1)*len;i++){x[i]=0;}
	if(!same){delete[]y;}
	// 截断逆变换：只还原前 t 个系数（原为 intt_dfs + 全部 invlen）
	intt_trunc(x,mlog2,lenlog2,t,tmp);
	invlen_fermat(x,mlog2,lenlog2,t,tmp);
	delete[]tmp;
	integer c;c.sign=a.sign*b.sign;
	c.num.resize(l);
	// 重组只遍历前 t 个元素
	for(int i=0,gap=m+1,gap1=k;i<t;i++)
	{
		int convi=gap1*i,xi=gap*i;
		for(int j=0;j<gap&&j<l-convi;j++)
		{
			c.num[convi+j]+=x[xi+j];
		}
	}
	delete[]x;
	ll carry=0;
	for(int i=0;i<l;i++)
	{
		carry+=c.num[i];
		c.num[i]=carry&Bmask;
		carry>>=Blen;
	}
	while(!c.num.back()&&c.num.size()>1){c.num.pop_back();}
	return c;
}

// ============ mul_mod_basemadd1core ============
// Pointwise multiplication in Z/(Base^m+1), extracted from nttmul.
//
// x and y point to canonical m+1-limb residues modulo Base^m+1; the result is
// written back to x.  If x == y the second b15rrii/fft is skipped.
void mul_mod_basemadd1core(ll* x, ll* y, int istart, int mlog2)
{
    x += istart;
    y += istart;
    if (mlog2 < 1 || mlog2 > log2lenmax - 1)
    {
        std::fputs("mul_mod_basemadd1core mlog2", stdout);
        exit(0);
    }

    const int m = 1 << mlog2;
    const int n4 = m;
    const int n = m << 2;

    // The caller's representation uses x[m] != 0 for the residue -1.
    if (y[m]) { integer::neg_fermat(x, x, m); return; }
    if (x[m]) { integer::neg_fermat(y, x, m); return; }

    const bool same = (x == y);

    // nttmul's maximum m is covered by the preallocated buffers. Larger
    // external kernels allocate their scratch buffers directly.
    double* xx;
    double* yy;
    bool own = false;
    if (n <= fftpre_max)
    {
        xx = ib_fft_xbuf;
        yy = same ? xx : ib_fft_ybuf;
    }
    else
    {
        xx = new double[n];
        yy = same ? xx : new double[n];
        own = true;
    }
    c2* xxx = reinterpret_cast<c2*>(&xx[0]);
    c2* yyy = reinterpret_cast<c2*>(&yy[0]);

    integer::b15rrii(x, mlog2, xxx);
    fft(xxx, n4);
    if (!same)
    {
        integer::b15rrii(y, mlog2, yyy);
        fft(yyy, n4);
    }
    for (int i = 0; i < n4; i++) { xxx[i] = xxx[i].mul(yyy[i]); }
    ifft(xxx, n4);
    {
        const double inv = 0.5 / n4;
        for (int i = 0; i < n4; i++) xxx[i] = xxx[i].mul(inv);
    }

    int index, j = 0, ilog2 = 0;
    u128 k = 0;
    for (int m2 = m >> 1; j < m2; j++)
    {
        cd w = integer::Wi(4 * j, index, ilog2, mlog2);
        xxx[2 * j] = xxx[2 * j].mul(c2(w, integer::Wi(4 * j + 1, index, ilog2, mlog2)));
        w = integer::Wi(4 * j + 2, index, ilog2, mlog2);
        xxx[2 * j + 1] = xxx[2 * j + 1].mul(c2(w, integer::Wi(4 * j + 3, index, ilog2, mlog2)));
    }

    for (j = 0; j < n4; j += 2)
    {
        ll t = (ll)(std::llround(xxx[j].r.a) + k);
        ll pre = t & Fmask;
        k = t >> Flen;
        t = std::llround(xxx[j].r.b) + k;
        ll pre1 = t & Fmask;
        k = t >> Flen;
        t = std::llround(xxx[j + 1].r.a) + k;
        ll pre2 = t & Fmask;
        k = t >> Flen;
        t = std::llround(xxx[j + 1].r.b) + k;
        k = t >> Flen;
        x[j >> 1] = pre + (pre1 << Flen) + (pre2 << (2 * Flen)) + ((t & Fmask) << (3 * Flen));
    }
    for (j = 0; j < n4; j += 2)
    {
        ll t = (ll)(std::llround(xxx[j].i.a) + k);
        ll pre = t & Fmask;
        k = t >> Flen;
        t = std::llround(xxx[j].i.b) + k;
        ll pre1 = t & Fmask;
        k = t >> Flen;
        t = std::llround(xxx[j + 1].i.a) + k;
        ll pre2 = t & Fmask;
        k = t >> Flen;
        t = std::llround(xxx[j + 1].i.b) + k;
        k = t >> Flen;
        x[(j >> 1) + (m >> 1)] = pre + (pre1 << Flen) + (pre2 << (2 * Flen)) + ((t & Fmask) << (3 * Flen));
    }

    x[m] = 0;
    ll carry = -(ll)k;
    for (j = 0; j < m && carry; j++)
    {
        carry += x[j];
        x[j] = carry & Bmask;
        carry >>= Blen;
    }
    if (j == m)
    {
        if (carry > 0)
        {
            for (j = 0; j < m && x[j] == 0; j++);
            if (j != m)
            {
                for (int t = 0; t < j; t++) { x[t] = Bmask; }
                x[j]--;
            }
            else { x[m] = 1; }
        }
        else
        {
            for (j = 0; j < m && x[j] == Bmask; j++);
            for (int t = 0; t < j; t++) { x[t] = 0; }
            x[j]++;
        }
    }

    if (own)
    {
        delete[] xx;
        if (!same) delete[] yy;
    }
}

// Returns a signed representative: sign = a.sign * b.sign, and the magnitude is
// (|a| * |b|) mod (Base^m+1) in the canonical [0, Base^m] form.
// a and b are already reduced inputs, so their lengths must be <= m.
integer mul_mod_basemadd1(const integer::view& a, const integer::view& b, int mlog2)
{
    if (mlog2 < 1 || mlog2 > log2lenmax - 1)
    {
        std::fputs("mul_mod_basemadd1 mlog2", stdout);
        exit(0);
    }
    const int m = 1 << mlog2;
    if (a.len <= 0 || b.len <= 0 || a.len > m || b.len > m)
    {
        std::fputs("mul_mod_basemadd1 len", stdout);
        exit(0);
    }

    std::vector<ll> x(m + 1, 0);
    for (int i = 0; i < a.len; i++) x[i] = a.ptr[i];

    const bool same = (a.ptr == b.ptr && a.len == b.len);
    std::vector<ll> y;
    if (!same)
    {
        y.assign(m + 1, 0);
        for (int i = 0; i < b.len; i++) y[i] = b.ptr[i];
    }

    mul_mod_basemadd1core(x.data(), same ? x.data() : y.data(), 0, mlog2);

    integer c;
    c.sign = a.sign * b.sign;
    c.num.assign(x.begin(), x.end());
    while (c.num.size() > 1 && c.num.back() == 0) c.num.pop_back();
    if (c.num.size() == 1 && c.num[0] == 0) c.sign = 1;
    return c;
}

// Decide whether the mod-B^m+1 FFT kernel is worth using.
// sum >= lenmaxdiv4 means operator* has already left fftmul;
// otherwise the direct fft must be at least twice the kernel size.
static bool use_fftmod(int la, int lb, int mlog2)
{
    int sum = la + lb;
    return sum >= lenmaxdiv4 || (sum >> mlog2) >= 2;
}

// a*b = ref*Base^m + low.  ref is the given high part (len limbs, with
// ref < Base^(m-1) as the caller's precondition).  Compute the low part:
//   (a*b) mod (Base^m+1) == low - ref (mod Base^m+1)
//   low == (low - ref) + ref (mod Base^m+1)
// Since low < Base^m, the canonical residue is low itself.
integer mul_underm(const integer::view& a, const integer::view& b,
                   ll* ref, int m, int len)
{
    if (m < 2 || (m & (m - 1)) || m > (1 << (log2lenmax - 1)) ||
        a.len <= 0 || b.len <= 0 || a.len > m || b.len > m ||
        len <= 0 || len > m || a.sign * b.sign < 0)
    {
        std::fputs("mul_underm arg", stdout);
        exit(0);
    }
    if (len == m && ref[m - 1] != 0)
    {
        std::fputs("mul_underm ref", stdout);
        exit(0);
    }
    int mlog2 = 0;
    while ((1 << mlog2) < m) mlog2++;

    // Small-scale path: only the low m limbs are needed, so use the multiply
    // window [0,m) directly.
    if (std::min(a.len, b.len) < 200)
    {
        integer::view av = a, bv = b;
        if (av.len < bv.len) std::swap(av, bv);
        integer low = integer::multiply(av.ptr, av.len, bv.ptr, bv.len, 1, 0, m);
        low.num.resize(m, 0);
        while (low.num.size() > 1 && low.num.back() == 0) low.num.pop_back();
        low.sign = 1;
        return low;
    }

    // The wrapper checks a.len, b.len <= m.  The decomposition below assumes
    // a nonnegative product (a.sign and b.sign have the same sign).
    integer r = mul_mod_basemadd1(a, b, mlog2);

    // sum = r + ref; both are < Base^m+1, so sum < 2*(Base^m+1).
    std::vector<ll> sum(m + 2, 0);
    for (int i = 0; i < (int)r.num.size() && i <= m; i++) sum[i] = r.num[i];
    ll carry = 0;
    for (int i = 0; i <= m; i++)
    {
        const ll ri = ((i < len) ? ref[i] : 0);
        const ll v = sum[i] + ri + carry;
        sum[i] = v & Bmask;
        carry = v >> Blen;
    }

    // Base^m+1 has limbs [1, 0, ..., 0, 1].  Since sum < 2*(Base^m+1),
    // at most one subtraction is needed.
    bool ge = sum[m] > 1;
    if (sum[m] == 1)
    {
        for (int i = 0; i < m && !ge; i++) ge = (sum[i] != 0);
    }
    if (ge)
    {
        sum[m]--;
        ll borrow = 1;
        for (int i = 0; i <= m; i++)
        {
            ll t = sum[i] - borrow;
            borrow = (t < 0);
            if (borrow) t += Base;
            sum[i] = t;
        }
    }
    if (sum[m] != 0)
    {
        std::fputs("mul_underm low", stdout);
        exit(0);
    }

    integer low;
    low.sign = 1;
    low.num.assign(sum.begin(), sum.begin() + m);
    while (low.num.size() > 1 && low.num.back() == 0) low.num.pop_back();
    return low;
}

// Complete a*b using the already-trusted high part ref; ref[0] is limb m.
integer mul_known_high_ref(const integer::view& a, const integer::view& b,
                           const integer::view& ref, int m, int need)
{
    if (m < 0)
    {
        std::fputs("mul_known_high_ref m", stdout);
        exit(0);
    }

    const bool use_multiply = std::min(a.len, b.len) < 200;
    const int mult_start = std::max(0, a.len + b.len - need - 3);

    const ll* rp = ref.ptr;
    int rlen = ref.len;
    int start = m;
    while (rlen > 0 && (rp[0] == 0 || rp[0] == Bmask))
    {
        rp++;
        rlen--;
        start++;
    }
    if (rlen > 0)
    {
        rp++;
        rlen--;
        start++;
    }

    int split = 2, split_log2 = 1;
    const int split_max = 1 << (log2lenmax - 1);
    while (split < start && split < split_max)
    {
        split <<= 1;
        split_log2++;
    }
    const int drop = split - start;
    const int nleft = rlen - drop;
    if (rlen <= 0 || split < 16 || split < start || nleft <= 0 ||
        a.len > split || b.len > split || nleft > split ||
        (nleft == split && rp[drop + nleft - 1] != 0) ||
        (use_multiply && mult_start >= split) ||
        (!use_multiply && !use_fftmod(a.len, b.len, split_log2)))
    {
        return integer::karamul(a, b, mult_start);
    }
    rp += drop;
    rlen = nleft;

    integer low;
    std::vector<ll> high;
    const ll* hp = rp;
    if (use_multiply)
    {
        integer::view av = a, bv = b;
        if (av.len < bv.len) std::swap(av, bv);
        integer band = integer::multiply(av.ptr, av.len, bv.ptr, bv.len,
                                         1, mult_start, split + 1);
        ll delta = rp[0] - (split < (int)band.num.size() ? band.num[split] : 0);
        if (delta < 0) delta += Base;
        high.assign(rp, rp + rlen);
        if (delta)
        {
            ll t = high[0] - delta;
            ll borrow = (t < 0);
            high[0] = borrow ? t + Base : t;
            for (int i = 1; i < rlen && borrow; i++)
            {
                t = high[i] - borrow;
                borrow = (t < 0);
                high[i] = borrow ? t + Base : t;
            }
        }
        hp = high.data();
        low = std::move(band);
    }
    else
    {
        low = mul_underm(a, b, const_cast<ll*>(rp), split, rlen);
    }

    integer c;
    c.sign = a.sign * b.sign;
    c.num.resize(split + rlen);
    for (int i = 0; i < split; i++)
    {
        c.num[i] = (i < (int)low.num.size()) ? low.num[i] : 0;
    }
    for (int i = 0; i < rlen; i++)
    {
        c.num[split + i] = hp[i];
    }
    while (c.num.size() > 1 && c.num.back() == 0) c.num.pop_back();
    if (c.num.size() == 1 && c.num[0] == 0) c.sign = 1;
    return c;
}

// ============ reciprocal / isqrt / root / shiftpow / div_newton / div_bz / divide ============

integer integer::reciprocal(const view& n,int l)
{
	l++;
	view vn = n;
	int z = 0;
	while (z < vn.len - 2 && vn.ptr[z] == 0) { z++; }
	if (z > 0 && z < l) { vn = view(n, z); l -= z; }
	int k = 1;
	int t = vn.len + k;
	int b;
	integer tmp,xt = div_native<1>(integer(1).shift(3), view(vn.ptr, vn.len - 2, vn.len - 1, vn.sign), tmp);
	std::vector<int>xtsize;
	int k1 = l - xt.num.size() + 1; k1 += ((k1 & 1) == 0);
	while (k1 > 5) { k1 = k1 / 2 + 1; k1 += ((k1 & 1) == 0); xtsize.push_back(k1); }
	while (t < l) {
		if (t + k >= l) { k = l - t; }
		else if (!xtsize.empty() && xtsize.back() > xt.num.size() && xtsize.back() - xt.num.size() < k) { k = xtsize.back() - xt.num.size(); xtsize.pop_back(); }
		int need = xt.num.size() + k + 2;
		b = 0;
		tmp = shiftmul(xt, xt, need, b);

		// Expand the second shiftmul so that its b offset is known before the
		// product.  The product T = (n>>b1)*(tmp>>b2) satisfies
		// T >> (t-b) ~= xt; use that known high part with mul_known_high.
		const int b1 = std::max(0, vn.len - need);
		const int b2 = std::max(0, (int)tmp.num.size() - need);
		b += b1 + b2;
		const int m = t - b;
		if (m <= 0)
		{
			std::fputs("reciprocal m", stdout);
			exit(0);
		}
		view nshift(vn, b1);
		view tshift(tmp, b2);
		tmp = mul_known_high_ref(nshift, tshift, view(xt), m, need);

		xt = (xt + xt).shift(k);
		view tmpview(tmp, -(b + k - t));
		abssub(xt.num.data(), xt.num.size(), tmpview.ptr, tmpview.len);
		while (xt.num.back() == 0 && xt.num.size() > 1) { xt.num.pop_back(); }
		t += k;
		k = xt.num.size() - 1;
		while (!xtsize.empty() && xt.num.size() >= xtsize.back()) { xtsize.pop_back(); }
	}
	xt.div2pow(Blen);
	return xt;
}

integer integer::root(int m,bool floor,int zero)const//zero是浮点补丁
{
	if (!num.back() || m == 1) { return *this; }
	if (m < 1||(zero&&m==2)) { std::fputs("root1", stdout); exit(0); }
	if (m == 2) { return isqrt(floor); }
	int ns = num.size()+zero;
	int f = ns / m + (ns % m != 0);
	const bool useyk = f > 800;
	int k = 1 + (f > 1), need = k + 1, b, b1;
	//view h(*this, m * (f - k));
	//double guess = h.len == 1 ? log(h.ptr[0]) : log(((ll)h.ptr[h.len - 1] << Blen) + h.ptr[h.len - 2]) + (h.len - 2) * logBase;
	int  hlen=ns-m*(f-k);
	double guess = hlen == 1 ? log(num.back()) : log(((double)num[num.size()- 1]*Base) + num[num.size() - 2]) + (hlen - 2) * logBase;
	integer target = (i128)exp(guess / m);
	integer xt = integer(1).shift(k), q = integer(1).shift(k - 1);
	ll rate = (ll)1 << 50;
	if(target.sign<0||q.absbigger(target, 1)||target.absbigger(xt, 1)){rate=0;}
	int leftshift;
	double xtdb=pow(Base,k);
	while(xtdb-q.toi128()>0.1*xtdb&&(xt-q).absbigger(integer(1),0))
	{
		integer mid = xt + q;
		mid.div2pow(1);
		if (rate>1) { mid = (target * (rate - 1) + mid) / rate;}
		b = 0;
		integer tmp = shiftpow(mid, m, need, b);
		leftshift = m * (f - k) + b;
		if (leftshift<zero||(leftshift-zero < num.size() && !tmp.absbigger(view(*this, leftshift-zero), 0)))
		//由于tmp.size<2*need,而*this在浮点大小root处大小3*l,所以lefshift<zero就一定小
		{
			q = mid;
			if (rate&&q.absbigger(target, 1)) { target = q + 1; rate >>= 10; }
		}
		else
		{
			xt = mid;xtdb=xt.toi128();
			if (rate&&target.absbigger(xt, 1)) { target = xt - 1; rate >>= 10; }
		}
	}
	do
	{
		b = 0;
		integer tmp = shiftpow(xt, m - 1, need, b);
		int diff = std::max((int)tmp.num.size() - (int)xt.num.size()-1,0);
		view tmpview(tmp, diff);
		b1 = 0;
		integer tmp1 = shiftmul(xt, tmp, need, b1).shift(b1-diff);
		leftshift = m * (f - k) + b+diff;
		if (num.size() > leftshift-zero) {
			//std::cout<<f<<" "<<tmp1.num.size()<<"\n";
			view nview(*this, leftshift-zero);
			abssub(tmp1.num.data(), tmp1.num.size(), nview.ptr, nview.len);
			while (tmp1.num.size() > 1 && tmp1.num.back() == 0) { tmp1.num.pop_back(); }
		}
		q = div_native<1>(tmp1,tmpview,tmp1)/m;
	} while (q.sign > 0 && q.num.back() && (xt = xt - q).num.back());
	if (f > 1)
	{
		int p = k - 1;
		integer yt; int l, yk = 0;
		std::vector<int>kplan;
		int k1 = f; k1 += ((k1 & 1) == 1);
		while (k1 > 5) { k1 = k1 / 2 + 1; k1 += ((k1 & 1) == 1); kplan.push_back(k1); }
		bool again=f<10;
		while (k < f||again)
		//使用diff=(xt^m-n0)/(m*xt^(m-1)),xt-=diff
		//看似多算了xt^m但是由于有效长度翻倍,diff商长度约等于上一次xt长度而如果((m-1)*xt+n0/xt^(m-1))/m,这里的除法商长度是这一次结果xt的商长度
		//公式采用xt=(n/base^(f-k)*m)^(1/m),n0=n/base^(f-k)*m
		{
			xt.addsmall(1);
			again&=k<f;
			if (p + k > f) { p = f - k;}
			else if (!kplan.empty() && kplan.back() > k && kplan.back() - k < p) { p = kplan.back() - k; kplan.pop_back(); }
			need = xt.num.size() + p + 2, b = 0, b1 = 0;
			integer tmp = shiftpow(xt, m - 1, need, b);
			int diff = std::max((int)tmp.num.size() - (int)xt.num.size()-1,0);
			view tmpview(tmp, diff);
			integer tmp1 = shiftmul(xt, tmp, need, b1).shift(b1 + p-diff);//tmp1最大,决定*this折叠0边界
			leftshift = m * (f - k) + b+diff - p;
			if (num.size() > leftshift-zero) {
				//std::cout<<f<<" "<<tmp1.num.size()<<"\n";
				view nview(*this, leftshift-zero);
				int check = abssub(tmp1.num.data(), tmp1.num.size(), nview.ptr, nview.len);
				if (check < 0) { std::fputs("root2", stdout);exit(0); }
				while (tmp1.num.size() > 1 && tmp1.num.back() == 0) { tmp1.num.pop_back(); }
			}
			bool flag = useyk;
			if (useyk)
			{
				if (yt.num.empty())
				{
					l = 2 * tmpview.len;
					integer r;
					yt = divide(integer(1).shift(l), tmpview, r);
				}
				else
				{
					yk = tmpview.len - (int)yt.num.size();
					need = yt.num.size() + yk + 2, b = 0;
					integer ytmp = shiftmul(yt, yt, need, b);
					ytmp = shiftmul(tmpview, ytmp, need, b);
					view ytmpview(ytmp, -(yk - l + b));
					yt = (yt + yt).shift(yk);
					abssub(yt.num.data(), yt.num.size(), ytmpview.ptr, ytmpview.len);
					while (yt.num.back() == 0 && yt.num.size() > 1) { yt.num.pop_back(); }
					l += yk;
				}
				need = tmp1.num.size() - tmpview.len + 1, b = 0;
				if (need > 7)
				{
					q = shiftmul(tmp1, yt, need, b);
					view qview(q, l- b);
					integer prod = karamul(qview, tmpview);
					tmp1.sign = abssub(tmp1.num.data(), tmp1.num.size(), prod.num.data(), prod.num.size());
					while (tmp1.num.back() == 0 && tmp1.num.size() > 1) { tmp1.num.pop_back(); }
					integer q1= divide(tmp1, tmpview, tmp1);
					q = addorsub(qview.ptr, qview.len, qview.sign, q1.num.data(), q1.num.size(), q1.sign, 1);
					if (tmp1.sign == -1 && tmp1.num.back()) { q.addsmall(-1); }
					q = q / m;
				}
				else { flag = 0; }
			}
			if (!flag)
			{
				//std::cout<<tmp1.num.size()-tmp.num.size()<<" "<<xt.num.size()<<"\n";
				q = divide(tmp1,tmpview,tmp1) / m;
			}
			xt = xt.shift(p);
			abssub(xt.num.data(), xt.num.size(), q.num.data(), q.num.size());
			while (xt.num.size() > 1 && xt.num.back() == 0) { xt.num.pop_back(); }
			l += p;
			k += p;
			p = xt.num.size() - 2;
			if(p>2&&p<6&&zero){p--;}//浮点版本的等价again机制
			while (!kplan.empty() && k >= kplan.back()) { kplan.pop_back(); }
		}
	}
	xt.addsmall(-1);
	need = num.size() << 1;
	if (floor&&shiftpow(xt, m, need, b).absbigger(*this, 0)) { xt.addsmall(-1); }
	xt.sign=sign;
	return xt;
}

integer integer::shiftpow(const integer& x, int n, int need, int& b)
{
	integer a(x), ans = n & 1 ? x : 1;
	int b1 = 0;
	while (n >>= 1)
	{
		b1 <<= 1;
		a = shiftmul(a, a, need, b1);
		if (n & 1) { ans = shiftmul(ans, a, need, b); b += b1; }
	}
	return ans;
}
integer integer::div_newton(const view& a, const view& b, integer& r,int mod)
{
	const bool wantq = (mod != 2);
	const bool eps = (mod == 3);
	int la = a.len, lb = b.len;
	int n =std::min(24.0, la*1.0 / lb+1.5);
	int l = (la - lb) / n + 3,l0=(la - lb) / (n+1) + 3;
	while (l >= 512) { l >>= 1;l0>>=1;}
	if(l>255&&l0<256){n++;}
	l = (la - lb) / n + lb + 2;
	integer xt=reciprocal(b,l);xt.addsmall(-xt.sign);
	if(r.num.data()!=a.ptr||r.num.size()!=a.len){r=a;}
	integer q; 
	if(wantq){q.num.assign(la - lb + 1, 0);}
    view bview;double*db;
    if(n>1){trycatch();bview.sign=0;}
	for (int i = 0; i < n && r.num.size() > lb + 4; i++) {
		int lr = r.num.size(), start = lr - l;
		const bool mode1start = (mod == 1 && start < 0);
		if (start < 0) { start = 0; }
		view cutview(r.num.data(), start, lr - 1, r.sign);
		int need = cutview.len - lb + 2, shift = 0;
        if(lastview.sign>0&&need<lastview.len&&need*1.3>lastview.len){need=lastview.len;}
		if(mode1start){need++;}
		integer p = shiftmul(cutview,xt, need, shift);
		view pview(p, l - shift);
		if(start==0&&(eps||mode1start))
		{
			bool fast = eps;
			if(mode1start)
			{
				int fracpos = l - shift - 1;
				fast = fracpos >= 0 && fracpos < (int)p.num.size()
					&& p.num[fracpos] >= 100 && p.num[fracpos] <= Base - 100;
			}
			if(fast)
			{
				q.shiftadd(pview, start);
				if(n>1){endcatch();if(bview.sign>0){delete[]db;}}
				while (q.num.size() > 1 && q.num.back() == 0) { q.num.pop_back(); }
				q.sign = a.sign * b.sign;
				return q;
			}
		}
        view lastviewtmp;double*lastytmp;
        lastviewtmp=lastview,lastytmp=lasty;
        lastview=bview,lasty=db;
		integer now = karamul(pview,b);
        bview=lastview,db=lasty;
        lastview=lastviewtmp,lasty=lastytmp;
		if (abssub(r.num.data() + start, std::min(l, lr), now.num.data(), now.num.size()) < 0) { std::fputs("div_newton1", stdout); exit(0); }
		if(wantq){q.shiftadd(pview, start);}
		while (!r.num.back() && r.num.size() > 1) { r.num.pop_back(); }
	}
    if(n>1){endcatch();if(bview.sign>0){delete[]db;}}
	if (r.num.size() > lb + 4) { std::fputs("div_newton2", stdout); exit(0); }
	if(wantq)
	{
		q.shiftadd(div_native<1>(r, b, r), 0);
		while (q.num.size() > 1 && q.num.back() == 0) { q.num.pop_back(); }
	}
	else{div_native<0>(r, b, r);}
	q.sign = a.sign * b.sign;
	r.sign = a.sign;
	return q;
}

integer integer::div_bz(const view& a, const view& b, integer& r)
{
	int m=1; ll back=b.ptr[b.len-1];
	while(Base>(back<<m)){m++;}m--;
	bool needcopy=r.num.data()!=a.ptr||r.num.size()!=a.len;
	r.num.reserve(a.len+1);
	if(needcopy){r=a;}
	r.mul2pow(m);
	if(r.num.size()==a.len){r.num.push_back(0);}
	integer bb=b;bb.mul2pow(m);
	int bblen=bb.num.size(),bblen2=bblen*3/2;
	integer q;q.num.resize(r.num.size()-bblen+1);
	int i=r.num.size()-bblen2;
	while(i>-1)
	{
		div_3n_2n(r.num.data()+i,bblen2,bb.num.data(),bblen,q,i);
		i-=bblen2-bblen;
		int j=i;
		while(j+bblen2>0&&r.num[j+bblen2-1]==0){j--;}
		if(i!=j){i=j+(r.num[j+bblen2-1]>=bb.num.back());}
	}
	i+=bblen2;
	if(i){div_3n_2n(r.num.data(),i,bb.num.data(),bblen,q,0);}
	r.num.resize(bblen);
	while(r.num.size()>1&&r.num.back()==0){r.num.pop_back();}
	while(q.num.size()>1&&q.num.back()==0){q.num.pop_back();}
	r.div2pow(m);
	r.sign=a.sign;
	q.sign=a.sign*b.sign;
	return q;
}

integer integer::divide(const view& a, const view& b, integer& r, bool wantq)
{
    int la = a.len, lb = b.len;
    if (la < lb) { r = a; return 0; }
    float f = (float)la / lb;
    int qlen = la - lb;
    if (lb > 20)
    {
        if (f < 2.6f)
        {
            if (qlen >= 1024)
            {
                return div_newton(a, b, r, wantq ? 0 : 2);
            }
            if (qlen >= 28) { return div_bz(a, b, r); }
        }
        else if (qlen > 80)
        {
            return div_newton(a, b, r, wantq ? 0 : 2);
        }
    }
    if (wantq) { return div_native<true>(a, b, r); }
    else       { return div_native<false>(a, b, r); }
}

integer integer::shortquotient(const view& a, const view& b)
{
	int ql = a.len - b.len + 1;
	int t = b.len - (ql + 2);
	view ahi(a, t - 1), bhi(b, t);
	integer rem;
	integer Q = divide(ahi, bhi, rem);
	integer q = Q;
	q.div2pow(Blen);
	ll frac = Q.num[0];
	if (frac >= 10 && frac <= Base - 10) { return q; }
	//高部分已经减去 q*bhi*base^t，只需再减去 q*b0；若余数为负则商偏大 1
	integer high = rem + karamul(bhi, view(&frac, 0, 0, 1));
	integer R = high.shift(t - 1);
	if (t > 1) { R = R + integer(view(a.ptr, 0, t - 2, 1)); }
	integer low = karamul(view(q), view(b.ptr, 0, t - 1, 1));
	if (!R.absbigger(low, 1)) { q.addsmall(-1); }
	return q;
}

integer integer::mod_positive(const integer& b)const
{
	integer r;
	divide(*this, b, r,0);
	if (r.sign < 0 && r.num.back())
	{
		r.num.resize(b.num.size());
		abssub(r.num.data(), r.num.size(), b.num.data(), b.num.size());
		while (r.num.back() == 0 && r.num.size() > 1) { r.num.pop_back(); }
		r.sign = 1;
	}
	return r;
}

int integer::ctz()const
{
	if(!num.back()){std::fputs("ctz", stdout);exit(0);}
	int i = 0;
	for (; i < num.size() - 1 && num[i] == 0; i++);
	ll h = num[i]; i *= Blen;
	while ((h & 1) == 0) { h >>= 1; i++; }
	return i;
}

void integer::mod2pow(int n)
{
	int end = n / Blen; n %= Blen;
	if (end >= num.size()) { return; }
	num[end] &= (1LL << n) - 1;
	num.resize(end + 1);
	while(num.size()>1&&!num.back()){num.pop_back();}
}

void integer::div2pow(int n)
{
	if(n<1){return;}
	int start = n / Blen, i = 0; n %= Blen;
	int m = Blen - n; ll mask = (1LL << n) - 1;
	for (; start + 1 < num.size(); i++)
	{
		ll low = num[start] >> n, high = num[++start] & mask;
		num[i] = low | (high << m);
	}
	if (start >= num.size()) { num[i] = 0; }
	else
	{
		ll h = num[start] >> n;
		if (h) { num[i] = h; }
		else { num[i] = 0; i -= i > 0; }
	}
	num.resize(i + 1);
}

void integer::mul2pow(int n)
{
	if (!num.back()||n<1) { return; }
	int start = n / Blen; n %= Blen;
	int m = Blen - n, ns = num.size(); ll mask = (1LL << m) - 1;
	num.resize(start + ns + 1);
	for (int i = ns; i > 0; i--)
	{
		ll high = num[i] & mask, low = num[i - 1] >> m;
		num[start + i] = low | (high << n);
	}
	num[start] = (num[0] & mask) << n;
	for (int i = 0; i < start; i++) { num[i] = 0; }
	if (num.back() == 0) { num.pop_back(); }
}

integer integer::shift(int n)const
{
	if (!num.back() || !n) { return *this; }
	if ((int)num.size() + n < 1) { return 0; }
	integer c;
	if (n > 0)
	{
		c.num.resize(n, 0);
		c.num.insert(c.num.end(), num.begin(), num.end());
	}
	else
	{
		c.num.insert(c.num.begin(), num.begin() - n, num.end());
	}
	c.sign = sign;
	return c;
}

void integer::addsmall(int n)
{
	num[0] += sign == 1 ? n : -n;
	int l = num.size();
	if (num[0] >= Base)
	{
		num[0] -= Base;
		int i;
		for (i = 1; i < l && ++num[i] == Base; i++) { num[i] = 0; }
		if (i == l) { num.push_back(1); }
	}
	else if (num[0] < 0)
	{
		if (l == 1) { num[0] *= -1; sign *= -1; return; }
		num[0] += Base;
		int i;
		for (i = 1; i < l && --num[i] == -1; i++) { num[i] = Base - 1; }
		if (!num.back()) { num.pop_back(); }
	}
}

void integer::mul_core(std::vector<integer>& level, int& zeros)
{
	int s, s2;
	while ((s = level.size()) > 1)
	{
		s2 = s / 2;
		std::vector<integer> nextlevel;
		nextlevel.reserve(level.size());
		for (int k = 0; k < s2; k++)
		{
			integer& a = level[k];
			integer& b = level[k + s2];
			int i = 0;
			while (i < (int)a.num.size() - 1 && a.num[i] == 0) i++;
			zeros += i; view a_view(a, i);
			i = 0;
			while (i < (int)b.num.size() - 1 && b.num[i] == 0) i++;
			zeros += i; view b_view(b, i);
			nextlevel.push_back(karamul(a_view, b_view));
			integer u,v;
			std::swap(a,u);
		 	std::swap(b,v);
		}
		if (s % 2) { nextlevel.push_back(level.back()); }
		level = std::move(nextlevel);
	}
}
integer power(const integer& b, const integer& c)
{
	if (c.sign == -1 || c.num.size() > 1) { std::fputs("power", stdout); exit(0); }
	ll n = c.num[0];
	integer a(b), ans = n & 1 ? b : 1;
	while (n >>= 1)
	{
		a = a * a;
		if (n & 1) { ans = ans * a; }
	}
	return ans;
}
#include <unordered_map>
// ===== shulun mapped section =====
#if  shulun>0
// ============ 类外自由函数（前半） ============
static inline i128 iabs128(i128 x){ return x<0?-x:x; }
integer C_core(int e, int s, int  e_s, int& zeros)
{
	int a, b = (e + e % 2) / 2;
	std::vector<int>u(b, 1);
	for (int i = 1; 2 * (a = 2 * i * (i + 1)) <= e - 1; i++)
	{
		if (u[i])
		{
			for (int j = a; j < b; j += 2 * i + 1) { u[j] = 0; }
		}
	}
	std::vector<int>p;
	for (int i = 1; i < b; i++) { if (u[i]) { p.push_back(2 * i + 1); } }
	auto cnt = [](int n, int p)->int {
		int a = 0; ll c = p;
		while (n >= c) { a += n / (int)c; c *= p; }
		return a;
	};
	a = cnt(e, p[0]) - cnt(s, p[0]) - cnt(e_s, p[0]);
	u.clear();
	for (int i = 1; i < p.size(); i++)
	{
		b = cnt(e, p[i]) - cnt(s, p[i]) - cnt(e_s, p[i]);
		if (a != b)
		{
			u.push_back(i); u.push_back(a); a = b;
		}
	}u.push_back(p.size()), u.push_back(a);
	auto mul_lambda = [&p](int s, int e)->integer {
		std::vector<integer>l;
		for (e--; s < e; s += 2)
		{
			l.push_back((ll)p[s] * p[s + 1]);
		}
		if (s == e) { l.push_back(p[e]); }
		integer::mul_core(l, s);
		return l.back();
	};
	std::vector<integer>l;
	b = cnt(e, 2) - cnt(s, 2) - cnt(e_s, 2);
	for (int i = 0, j = 0; i < u.size() - 1; j = u[i], i += 2)
	{
		l.push_back(power(mul_lambda(j, u[i]), u[i + 1]));
	}
	integer::mul_core(l, s);
	l[0].mul2pow(b%Blen);
	zeros += b / Blen;
	return l[0];
}

integer mul(std::vector<integer>& level)
{
	if(level.empty()){return 1;}
	int zeros = 0; integer::mul_core(level, zeros); return level.back().shift(zeros);
}

integer A_core(int e, int s, int& zeros)
{
	if (s > 10000 && (e >> 2) < s) { return C_core(e, e - s, 0, zeros); }
	std::vector<integer> level; level.reserve(s / 2 + 10);
	for (s = e - s + 1; s < e; s += 2)
	{
		level.push_back((ll)s * (s + 1));
	}
	if (s == e) { level.push_back(e); }
	integer::mul_core(level, zeros);
	return level.back();
}

integer A(int e, int s)
{
	if (s < 1) { return 1; }int zeros = 0;
	return A_core(e, s, zeros).shift(zeros);
}

integer fac(int n)
{
	if (n < 10000) { return A(n, n - 1); }
	int zeros = 0, n2 = n / 2;
	integer f = A_core(n2, n2 - 1, zeros); f = f * f; zeros <<= 1;
	if (n & 1) { f = f * n; n--; }
	return (C_core(n, n2, n - n2, zeros) * f).shift(zeros);
}

integer C(int e, int s)
{
	s = std::min(s, e - s);
	if (s < 2) { return s ? e : 1; }
	if (s * 100 < e * 3) { return A(e, s) / A(s, s - 1); }
	int zeros = 0; return  C_core(e, s, e - s, zeros).shift(zeros);
}

void gcdshift(integer& x, integer& y, const integer& q)
{
	std::swap(x, y), y = y - q * x;
}

void gcdshift1(integer& x, integer& y, const integer& A, const integer& B, const integer& C, const integer& D)
{
	integer tmp;
	std::swap(tmp, x), x = A * tmp + C * y, y = B * tmp + D * y;
}

void gcdshift2(integer& a, integer& b, integer& c, integer& d,
			   const integer& A, const integer& B, const integer& C, const integer& D)
{
	integer u, v;
	std::swap(u, a); a = u * A + b * C; b = u * B + b * D;
	std::swap(v, c); c = v * A + d * C; d = v * B + d * D;
}
template<typename T>
void gcdshift1_inplace(integer&x, integer&y, T A, T B,T C,T D)
{
int i = 0; i128 kx = 0, ky = 0;
for (; i < (int)y.num.size(); i++) {
i128 xi = x.num[i], yi = y.num[i];
kx += A * xi + C * yi;
ky += B * xi + D * yi;
x.num[i] = (ll)(kx & Bmask); kx >>= Blen;
y.num[i] = (ll)(ky & Bmask); ky >>= Blen;
}
for (; i < (int)x.num.size(); i++) {
kx += A * x.num[i];
x.num[i] = (ll)(kx & Bmask); kx >>= Blen;
}
while (x.num.size() > 1 && x.num.back() == 0) x.num.pop_back();
while (y.num.size() > 1 && y.num.back() == 0) y.num.pop_back();
}

void gethigh(integer&x,integer&y,i128&xh,i128&yh)
{
xh = x.num.back(), yh = y.num.back();
if (x.num.size() > 1)
{
xh = (xh << Blen) + x.num[x.num.size() - 2];
if (x.num.size() == y.num.size())
{
yh = (yh << Blen) + y.num[y.num.size() - 2];
}
}
}

// 将 gethigh 的 120-bit 近似值缩到 ll，作为 lehmer 的快速路径。
// 返回 false 表示缩到 55 bit 后有一个变成 0，必须走 i128 原路径。
static bool gethigh_shift_ll(integer&x,integer&y,ll&xh,ll&yh,i128&xh0,i128&yh0)
{
	gethigh(x,y,xh0,yh0);
	i128 a=xh0,b=yh0;
	while((a>>55)||(b>>55)){a>>=1;b>>=1;}
	if(!a||!b){return false;}
	xh=(ll)a; yh=(ll)b;
	return true;
}

template<class T>
static bool lehmer_core(integer& x, integer& y, T xh,T yh, integer* a, integer* b, integer* c, integer* d)
{
T A = 1, B = 0, C = 0, D = 1, q, u, v, check;
while ((u = yh + B) && (v = yh + D) && (check = xh + C - (q = (xh + A) / u) * v) > -1 && check < v)
{
u = A, A = B, B = u - B * q;
u = C, C = D, D = u - C * q;
u = xh, xh = yh, yh = u - yh * q;
}
if (B)
{
gcdshift1_inplace(x,y,A,B,C,D);
auto shift2 = [](integer& a, integer& b, i128 A, i128 B, i128 C, i128 D) {
int i = 0; i128 ka = 0, kb = 0;
if (!b.num.back()) b.sign = -a.sign;
for (; i < a.num.size(); i++) {
ll ai = a.num[i], bi = b.num[i];
ka += iabs128(A * ai - C * bi);
kb += iabs128(B * ai - D * bi);
a.num[i] = (ll)(ka & Bmask); ka >>= Blen;
b.num[i] = (ll)(kb & Bmask); kb >>= Blen;
}
for (; i < b.num.size(); i++) {
ka += iabs128(C * b.num[i]);
kb += iabs128(D * b.num[i]);
a.num.push_back((ll)(ka & Bmask)); ka >>= Blen;
b.num[i] = (ll)(kb & Bmask); kb >>= Blen;
}
while (ka) { a.num.push_back((ll)(ka & Bmask)); ka >>= Blen; }
while (kb) { b.num.push_back((ll)(kb & Bmask)); kb >>= Blen; }
b.sign *= (D > 0 ? 1 : -1);
a.sign = -b.sign;
};
if (a) {shift2(*a, *b, (i128)A, (i128)B, (i128)C, (i128)D);}
if (c) {shift2(*c, *d, (i128)A, (i128)B, (i128)C, (i128)D);}
}
return B != 0;
}

bool lehmer(integer& x, integer& y, integer* a, integer* b, integer* c, integer* d)
{
if (a) { a->sign *= x.sign; b->sign *= y.sign; }
if (c) { c->sign *= x.sign; d->sign *= y.sign; }
x.sign = y.sign = 1;
i128 xh0,yh0;
ll xhll,yhll;
if(gethigh_shift_ll(x,y,xhll,yhll,xh0,yh0))
{
return lehmer_core<ll>(x,y,xhll,yhll,a,b,c,d);
}
return lehmer_core<i128>(x,y,xh0,yh0,a,b,c,d);
}

template<typename T>
bool jacobi_lehmer(T xh,T yh,integer&x,integer&y,int&m,int&xl,int&yl)
{
	T A = 1, B = 0, C = 0, D = 1, q, u, v, check;
	while ((u = yh + B) && (v = yh + D) && (check = xh + C - (q = (xh + A) / u) * v) > -1 &&check < v)
	{
		bool odd=q&1;
		if(odd){if(check<<6<yh){break;}q++;}
		if(xl==3&&yl==3){m=-m;}
		u = A, A = B, B = u - B * q;
		u = C, C = D, D = u - C * q;
		u = xh, xh = yh, yh = u - yh * q;
		u = xl, xl = yl, yl = (u - yl * (q&3))&3;
		if(odd)
		{
			B=-B,D=-D,yh=-yh,yl=4-yl;
			if(xl==3){m=-m;}
		}
	}
	if(B){gcdshift1_inplace(x,y,A,B,C,D);return 1;}
	return 0;
}

int jacobi(const integer& a, const integer& b)
{
	if (b.num[0] % 2 == 0 || b.sign == -1) { std::fputs("jacobi", stdout); exit(0); }
	integer y(a.mod_positive(b)), x(b);
	int m = 1;
	while (y.num.back())
	{
		if (y.num[0] % 2 == 0)
		{
			int k = y.ctz();
			y.div2pow(k);
			int j = x.num[0] % 8;
			int s = (j == 1 || j == 7) ? 1 : -1;
			if (s == -1 && k % 2) { m = -m; }
		}
		if (y.num.size() == 1 && y.num[0] == 1) { return m; }
		int xl=x.num[0]&3,yl=y.num[0]&3;
		if(x.num.size()<y.num.size()+2)
		{
			i128 xh_,yh_;
			gethigh(x,y,xh_,yh_);
			i128 xh=xh_,yh=yh_;
			while(xh_>>55||yh_>>55){xh_>>=1,yh_>>=1;}
			if(!xh_||!yh_)
			{
				if(jacobi_lehmer(xh,yh,x,y,m,xl,yl)){continue;}
			}
			else if(jacobi_lehmer((ll)xh_,(ll)yh_,x,y,m,xl,yl)){continue;}
		}
		if(xl==3&&yl==3){m=-m;}
		x %=y;
		std::swap(x, y);
	}
	return b.num.size() == 1 && b.num[0] == 1;
}

void gcdshift3(integer&x,integer&xn,int m)
{
	const bool absadd=(x.sign==xn.sign);
	int h=(int)xn.num.size()+m+absadd-(int)x.num.size();
	if(h>0){x.num.insert(x.num.end(),h,0);}
	if(absadd)
	{
		x.shiftadd(xn,m);
	}
	else
	{
		x.sign*=integer::abssub(x.num.data(),x.num.size(),xn.num.data(),xn.num.size(),m);
	}
	while(x.num.size()>1&&x.num.back()==0){x.num.pop_back();}
}
template<bool flag>
void hgcd(integer& x, integer& y, integer* a, integer* b, integer* c, integer* d)
{
	int m = x.num.size() / 2;
	if (m < 80)
	{
		if constexpr(!flag){std::fputs("hgcd:small  dont in loop", stdout);exit(0);}
		integer x0 = x, y0 = y;
		while (y.num.back() && y.num.size() >= m)
		{
			int l = y.num.size();
			if (!(l > m && x.num.size() < l + 2 && lehmer(x, y, a, b, nullptr, nullptr)))
			{
				integer q = integer::divide(x, y, x);
				gcdshift(*a, *b, q);
				std::swap(x, y);
			}
		}
		if (c && d)
		{
			if (y0.num.back())
			{
				integer rem;
				*c = integer::divide(x - *a * x0, y0, rem);
				if (!rem.num.empty() && rem.num.back()) { std::fputs("hgcd1", stdout); exit(0); }
				*d = integer::divide(y - *b * x0, y0, rem);
				if (!rem.num.empty() && rem.num.back()) { std::fputs("hgcd2", stdout); exit(0); }
			}
			else { *c = 0, *d = 1; }
		}
		return;
	}
	else if (y.num.size() - 1 < m) { return; }
	integer A(1), B(0), C(0), D(1), xn,yn;
	hgcd<1>(xn=integer::view(x.num.data(), m, x.num.size() - 1, x.sign),yn=integer::view(y.num.data(), m, y.num.size() - 1, y.sign), &A, &B, &C, &D);
	x.num.resize(m),y.num.resize(m);
	while(x.num.size()>1&&x.num.back()==0){x.num.pop_back();}
	while(y.num.size()>1&&y.num.back()==0){y.num.pop_back();}
	gcdshift1(x, y, A, B, C, D);
	gcdshift3(x,xn,m);
	gcdshift3(y,yn,m);
	if constexpr(flag){gcdshift2(*a, *b, *c, *d, A, B, C, D);}
	if (!y.num.back() || y.num.size() - 1 < m) { return; }
	D= integer::divide(x, y, x);
	if constexpr(flag)
	{
		gcdshift(*a,*b,D);
		gcdshift(*c,*d,D);
	}
	std::swap(x,y);
	if (y.num.back() && y.num.size() > m)
	{
		int k = 2 * m - (int)x.num.size();
		if (k<0) { std::fputs("hgcd", stdout); exit(0); }
		A=D=1,B=C=0;
		hgcd<1>(xn=integer::view(x.num.data(), k, x.num.size() - 1, x.sign),yn=integer::view(y.num.data(), k, y.num.size() - 1, y.sign), &A, &B, &C, &D);
		x.num.resize(k),y.num.resize(k);
		while(x.num.size()>1&&x.num.back()==0){x.num.pop_back();}
		while(y.num.size()>1&&y.num.back()==0){y.num.pop_back();}
		gcdshift1(x, y, A, B, C, D);
		gcdshift3(x,xn,k);
		gcdshift3(y,yn,k);
		if constexpr(flag){gcdshift2(*a, *b, *c, *d, A, B, C, D);}
	}
}

integer gcd(const integer& m, const integer& n)
{
	integer x(m), y(n);
	if (y.absbigger(x, 0)) { std::swap(x, y); }
	while (y.num.back())
	{
		while (y.num.size() > 768 && 10 * y.num.size() > 9 * x.num.size())
		{
			hgcd<0>(x, y,0,0,0,0);
		}
		if (y.num.back())
		{
			if (!(x.num.size() < y.num.size() + 2 && lehmer(x, y, 0, 0, 0, 0)))
			{
				integer::divide(x, y, x);
				std::swap(x, y);
			}
		}
	}
	x.sign = 1;
	return x;
}

integer euclid(const integer& m, const integer& n, integer& a, integer& c)
{
	integer x(m), y(n);
	bool change = 0;
	if (y.absbigger(x, 0)) { std::swap(x, y); change = 1; }
	a = 1;
	integer b(0);
	while (y.num.size() > 224)
	{
		while (10 * y.num.size() > 9 * x.num.size())
		{
			integer A(1), B(0), C(0), D(1);
			hgcd<1>(x, y, &A, &B, &C, &D);
			integer u = a;
			a = u * A + b * C;
			b = u * B + b * D;
		}
		if (y.num.size() > 224)
		{
			integer q = integer::divide(x, y, x);
			gcdshift(a, b, q);
			std::swap(x, y);
		}
	}
	while (y.num.back())
	{
		if (!(x.num.size() < y.num.size() + 2 && lehmer(x, y, &a, &b, nullptr, nullptr)))
		{
			integer q = integer::divide(x, y, x);
			gcdshift(a, b, q);
			std::swap(x, y);
		}
	}
	const integer& x0 = change ? n : m;
	const integer& y0 = change ? m : n;
	if (y0.num.back())
	{
		integer rem;
		c = integer::divide(x - a * x0, y0, rem);
		if (!rem.num.empty() && rem.num.back()) { std::fputs("euclid1", stdout); exit(0); }
	}
	else { c = 0; }
	if (x.sign == -1)
	{
		x.sign = 1;
		a.sign = -a.sign;
		c.sign = -c.sign;
	}
	if (change) { std::swap(a, c); }
	return x;
}

integer inv(const integer& a, const integer& p)
{
	integer s, t, g = euclid(p, a, s, t);
	if (!(g.num.size() == 1 && g.num[0] == 1) || !t.num.back()) { return 0; }
	return t.mod_positive(p);
}

integer invbasepower(const integer&a,int m)//a>0的奇数
{
	std::vector<int>mplan;
	mplan.push_back(m);
	while(m>1)
	{
		m=m/2+(m&1);
		mplan.push_back(m);
	}mplan.pop_back();
	ull x1=1; ll a1=a.num[0];
	for(int i=1;i<64;i<<=1)
	{
		x1=(ull)(((i128)x1*(2-((i128)a1*x1 & Bmask))) & Bmask);
	}
	integer  x=(ll)x1;x.num.resize(1);
	while(!mplan.empty())
	{
		m=mplan.back();mplan.pop_back();
		bool odd=m&1;m+=odd;
		integer tmp=integer::karamul(integer::view(a.num.data(), 0,std::min(m,(int)a.num.size())-1,1),x,0,m);
		while(tmp.num.size()>1&&tmp.num.back()==0){tmp.num.pop_back();}
		tmp.addsmall(-2);
		x=integer::karamul(x,integer::view(tmp.num.data(), 0,std::min(m,(int)tmp.num.size())-1, tmp.sign),0,m-odd);
		x.num.resize(std::min(m-odd,(int)x.num.size()));
		x.sign*=-1;
	}
	return x;
}
// ============ mont / mod 类成员函数 ============

integer::view mont::fastmod(const integer& x)
{
	return  integer::view(x.num.data(), 0, std::min((int)x.num.size() - 1, m - 1), x.sign);
}
void mont::init()
{
	m = p.num.size();
	integer n = integer(1).shift(m);
	a=invbasepower(p,m);
	a.sign*=-1;
	if(a.sign<0){a=a+n;}
	f = n % p;
	b = f * f % p;
}

bool mont::karamulchoosemultiply(integer::view a,integer::view b)
{
	if (a.len < b.len) { std::swap(a, b); }
	bool canfft=a.len + b.len <lenmaxdiv4;
	if (b.len < 180 || (b.len < 200 &&((!canfft)||a.len * b.len < 40000))) { return 1; }
	return 0;
}

integer mont::out(const integer& x)
{
	if(!x.num.back()){return 0;}
	integer tmp = integer::karamul(fastmod(x), a,0,m);
	integer::view tmpview=fastmod(tmp);
	integer u;
	int carry=0;
	if(karamulchoosemultiply(p,tmpview))
	{
		u=integer::karamul(p, tmpview,std::max(0,m-4));
		if(m>4)
		{
			bool add1=0;
			for(int i=0,end=std::min((int)x.num.size(),m-1);i<end;i++){add1|=x.num[i]!=0;}
			ll shouldbe=(Base-add1-(x.num.size()<m?0:x.num[m-1]))&Bmask;
			if(u.num.size()>=m){carry=u.num[m-1]>shouldbe;}
			//u(m-1)处来自低位量级eps=m*base^2/base^3=0,但是考虑全Bmask影响无法忽略eps=1
			//u(m-1)+carry=shouldbe mod base,由eps=1得carry=0或者1 
			//仅需修正u(m-1)=bmask,shouldbe=0情形,此时向上产生一个进位,判据u(m-1)>shouldbe
			//其余情况不会向上进位
			if(x.num.size()>=m){add1|=x.num[m-1]!=0;}
			carry+=add1;
			int end=m;
			if(u.num.size()<=m){u.num.resize(1);end=1;}
			for(int i=0;i<end;i++){u.num[i]=0;}
		}
	}
	else
	{
		int M=1,Mlog2=0;
		while(M<m){M<<=1;Mlog2++;}
		bool use_new=(Mlog2<=log2lenmax-1) &&
			use_fftmod((int)p.num.size(),tmpview.len,Mlog2);
		if(!use_new)
		{
			u=integer::karamul(p,tmpview,0);
		}
		else
		{
			// u = p*tmpview = a*B^m + b.  b is known from x+u == 0 mod B^m.
			// r = u mod (B^M+1), a = (b-r)*B^(M-m) mod (B^M+1).
			integer b;
			b.sign=1;
			b.num.resize(m,0);
			bool nz=false;
			for(int i=0;i<m;i++)
			{
				ll v=(i<(int)x.num.size())?x.num[i]:0;
				b.num[i]=v;
				nz|=v!=0;
			}
			if(nz)
			{
				for(int i=0;i<m;i++){b.num[i]=Bmask-b.num[i];}
				for(int i=0;i<m;i++)
				{
					if(++b.num[i]<Base){break;}
					b.num[i]=0;
				}
			}
			while(b.num.size()>1&&b.num.back()==0){b.num.pop_back();}

			u.sign=1;
			u.num.assign(2*m,0);
			for(int i=0;i<m;i++){u.num[i]=(i<(int)b.num.size())?b.num[i]:0;}

			integer r=mul_mod_basemadd1(integer::view(p),tmpview,Mlog2);
			b.num.resize(M+1,0);
			r.num.resize(M+1,0);
			integer::transform2_fermat<false,true>(b.num.data(),r.num.data(),M);

			const int L=M-m;
			for(int i=0;i<=M;i++){b.num[i]=0;}
			for(int i=0;i<=M;i++)
			{
				int j=i+L;
				if(j>=M){b.num[j-M]=r.num[i];}
			}
			for(int i=M-L-1;i>=0;i--){r.num[i+L]=r.num[i];}
			for(int i=0;i<L;i++){r.num[i]=0;}
			r.num[M]=0;
			integer::transform2_fermat<false,true>(r.num.data(),b.num.data(),M);
			for(int i=0;i<m;i++){u.num[m+i]=b.num[i];}
			while(u.num.size()>1&&u.num.back()==0){u.num.pop_back();}
		}
	}
	integer t=x+u;
	t.div2pow(m*Blen);
	t.addsmall(carry);
	if (!p.absbigger(t, 0))
	{
		integer::abssub(t.num.data(), t.num.size(), p.num.data(), p.num.size());
		while (t.num.size() > 1 && t.num.back()== 0) { t.num.pop_back(); }
	}
	return t;
}

integer mont::in(const integer& x)
{
	return out((x * b).mod_positive(p));
}

integer mont::add(const integer& u, const integer& v)
{
	integer ans(u + v);
	if (ans.absbigger(p, 1))
	{
		integer::abssub(ans.num.data(), ans.num.size(), p.num.data(), p.num.size());
		while (ans.num.size() > 1 && ans.num.back() == 0) { ans.num.pop_back(); }
	}
	return ans;
}

integer mont::sub(const integer& u, const integer& v)
{
	integer ans;
	if (u.absbigger(v, 1)) { ans = u; }
	else { ans = u + p; }
	integer::abssub(ans.num.data(), ans.num.size(), v.num.data(), v.num.size());
	while (ans.num.size() > 1 && ans.num.back() == 0) { ans.num.pop_back(); }
	return ans;
}

integer mont::pow_binary(const integer& x, const integer& y)
{
	const auto& l = y.num;
	if (l.size() == 1 && l[0] == 0) { return f; }
	integer u(x), v;
	bool k = 1;
	const int ls = l.size() - 1;
	for (int i = 0; i <= ls; i++)
	{
		ll m = l[i];
		for (int j = 0; j < Blen; j++)
		{
			if (m & 1)
			{
				if (k) { v = u; k = 0; }
				else { v = out(u * v); }
			}
			if (!(m >>= 1) && i == ls) { break; }
			u = out(u * u);
		}
	}
	return v;
}

integer mont::pow_exponent(const integer& u, const std::vector<int>& l, int w)
{
	if (l.empty()) { return f; }
	std::vector<integer>b; b.push_back(u);
	integer a = out(u * u); w = (1 << (w - 1)) - 1;
	for (int i = 0; i < w; i++)
	{
		b.push_back(out(a * b.back()));
	}
	const int ls = l.size();
	a = b[l[ls - 2]];
	for (int j = 0; j < l[ls - 1]; j++) { a = out(a * a); }
	for (int i = ls - 4; i > -1; i -= 2)
	{
		a = out(a * b[l[i]]);
		for (int j = 0; j < l[i + 1]; j++)
		{
			a = out(a * a);
		}
	}
	return a;
}

// ============ mod 类成员函数 ============

integer mod::pow_exponent_m(const integer& u, const std::vector<int>& l, int w)
{
	if (l.empty()) { return 1; }
	std::vector<integer>b; b.push_back(u);
	integer a = integer::karamul(u,u,0,m); a.mod2pow(m);
	w = (1 << (w - 1)) - 1;
	for (int i = 0; i < w; i++)
	{
		integer tmp = integer::karamul(a,b.back(),0,m);
		tmp.mod2pow(m);
		b.push_back(tmp);
	}
	const int ls = l.size();
	a = b[l[ls - 2]];
	for (int j = 0; j < l[ls - 1]; j++) { a = a * a; a.mod2pow(m); }
	for (int i = ls - 4; i > -1; i -= 2)
	{
		a = integer::karamul(a,b[l[i]],0,m);
		a.mod2pow(m);
		for (int j = 0; j < l[i + 1]; j++)
		{
			a = integer::karamul(a,a,0,m);
			a.mod2pow(m);
		}
	}
	return a;
}

mod::mod(const integer& x)
{
	if (x.num[0] & 1) { a1 = 1, m = 0; a.p = x; a.init(); return; }
	m = x.ctz();
	integer y = x; y.div2pow(m);
	if (a1 = (y.num.size() > 1 || y.num.back() > 1))
	{
		a.p = std::move(y); a.init();
		key=invbasepower(a.p,m/Blen+(m%Blen!=0));
		key.mod2pow(m);
	}
}

pairs mod::in(const integer& x)
{
	pairs ans;
	if (a1)
	{
		ans.f = a.in(x);
	}
	if (m)
	{
		ans.s = integer::view(x.num.data(), 0, std::min((int)x.num.size() - 1, m / Blen), x.sign);
		ans.s.mod2pow(m);
	}
	return ans;
}

pairs mod::mul(const pairs& u, const pairs& v)
{
	pairs ans;
	if (a1)
	{
		ans.f = a.out(u.f * v.f);
	}
	if (m)
	{
		ans.s =integer::karamul(u.s,v.s,0,m);
		ans.s.mod2pow(m);
	}
	return ans;
}

pairs mod::add(const pairs& u, const pairs& v)
{
	pairs ans;
	if (a1)
	{
		ans.f = a.add(u.f, v.f);
	}
	if (m)
	{
		ans.s = u.s + v.s;
		ans.s.mod2pow(m);
	}
	return ans;
}

pairs mod::sub(const pairs& u, const pairs& v)
{
	pairs ans;
	if (a1)
	{
		ans.f = a.sub(u.f, v.f);
	}
	if (m)
	{
		ans.s = u.s - v.s;
		ans.s.mod2pow(m);
	}
	return ans;
}

integer mod::out(const pairs& u)
{
	if (!a1) { return u.s; }
	integer x = a.out(u.f);
	if (!m) { return x; }
	integer tmp =integer::karamul(u.s - x,key,0,m);
	tmp.mod2pow(m);
	return x + a.p * tmp;
}

pairs mod::one()
{
	pairs ans;
	if (a1)
	{
		ans.f = a.f;
	}
	if (m)
	{
		ans.s = 1;
	}
	return ans;
}

pairs mod::zero()
{
	pairs ans;
	if (a1)
	{
		ans.f = 0;
	}
	if (m)
	{
		ans.s = 0;
	}
	return ans;
}

pairs mod::pow_exponent(const pairs& x, const std::vector<int>& l, int w)
{
	pairs ans;
	if (a1)
	{
		ans.f = a.pow_exponent(x.f, l, w);
	}
	if (m)
	{
		ans.s = pow_exponent_m(x.s, l, w);
	}
	return ans;
}

// ============ exponent / getw / power(x,n,p) ============

std::vector<int> exponent(const integer& a, int w)
{
	std::vector<int>l;
	int step = 0, now = 0, cnt = 0;
	for (int i = 0; i < a.num.size(); i++)
	{
		ll m = a.num[i]; bool last = (i + 1 == a.num.size());
		for (int j = 0; j < Blen && (!last || m); j++, m >>= 1)
		{
			int x = m & 1;
			if (x || now)
			{
				now += x << cnt;
				if (++cnt == w)
				{
					l.push_back(now / 2);
					l.push_back(step);
					cnt = now = 0; step = w;
				}
			}
			else { step++; }
		}
	}
	if (now)
	{
		l.push_back(now / 2);
		l.push_back(step);
	}
	return l;
}

int getw(const  integer& n)
{
	return std::min((int)n.num.size(), 4) + 1;
}

integer power(const integer& x, const integer& n, const integer& p)//p>1
{
	if (n.num.size() == 1)
	{
		ll m = n.num.back();
		integer a(x.mod_positive(p)), ans = m & 1 ? a : 1;
		while (m >>= 1)
		{
			a = a * a;
			a %=p;
			if (m & 1) { ans = ans * a ;ans%=p; }
		}
		return ans;
	}
	mod q(p); int w = getw(n);
	integer ans = q.out(q.pow_exponent(q.in(x), exponent(n, w), w));
	return ans.sign < 0 && ans.num.back() ? ans + p : ans;
}
// ============ shulun 段：素性 / QS ============
#endif
#if shulun>1

bool inside(int k, const std::initializer_list<int>& t) {
	for (int v : t) {
		if (v == k) { return 1; }
	}
	return 0;
}

bool miller(const integer& n, const std::initializer_list<int> t)
{
	if (n.sign == -1 || n.num.size() == 1 && n.num[0] == 1) { return 0; }
	if (n.num.size() == 1 && inside(n.num[0], t)) { return 1; }
	if (n.num[0] % 2 == 0) { return 0; }
	integer d(n - 1);
	int s = d.ctz();
	d.div2pow(s);
	mont q; q.p = n; q.init();
	const integer flag = q.p - q.f;
	int w = getw(n);
	std::vector<int> l = exponent(d, w);
	for (int e : t)
	{
		integer now = q.pow_exponent(q.in(e), l, w);
		if (now.num == q.f.num || now.num == flag.num) { continue; }
		int k;
		for (k = 0; k < s; k++)
		{
			now = q.out(now * now);
			if (now.num == flag.num) { break; }
		}
		if (k == s) { return 0; }
	}
	return 1;
}

bool lucas(const integer& x)
{
	if (x.num.size() == 1 && x.num[0] == 2) { return 1; }
	integer u;
	if (x.num[0] % 2 == 0 ||
		((inside(x.num[0] % 128, { 1, 9, 17, 25, 33, 41, 49, 57, 65, 73, 81, 89, 97, 105, 113, 121 }) &&
		  ((u = x.isqrt(0)) * u).num == x.num))) {
		return 0;
	}
	int t = 5, s = 1;
	while (true)
	{
		int D = t * s;
		int j = jacobi(D, x);
		if (j == -1) break;
		if (j == 0)
		{
			integer ad = D < 0 ? integer(-(ll)D) : integer((ll)D);
			if (ad.absbigger(x, 0) || ad.num != x.num) return 0;
		}
		t += 2; s = -s;
	}
	mont mq; mq.p = x; mq.init();
	integer one = mq.f;
	integer k = x + 1;
	int disc = t * s;
	int qpar = (1 - disc) / 4;
	integer q0 = mq.in(qpar);
	integer v = one;
	integer qk = q0;
	integer w = mq.sub(one, mq.add(qk, qk));
	ll top = k.num.back();
	int bits = ((int)k.num.size() - 1) * Blen;
	while (top) { bits++; top >>= 1; }
	for (int i = bits - 2; i > -1; i--)
	{
		integer x1 = mq.sub(mq.out(v * w), qk);
		if ((k.num[i / Blen] >> (i % Blen)) & 1)
		{
			integer qnext = mq.out(qk * q0);
			w = mq.sub(mq.out(w * w), mq.add(qnext, qnext));
			qk = mq.out(qnext * qk);
			v = x1;
		}
		else
		{
			v = mq.sub(mq.out(v * v), mq.add(qk, qk));
			qk = mq.out(qk * qk);
			w = x1;
		}
	}
	return !mq.sub(mq.add(w, w), v).num.back();
}

/* 原 lucas 实现（保留）
bool lucas(const integer& x)
{
	if (x.num.size() == 1 && x.num[0] == 2) { return 1; }
	integer u;
	if (x.num[0] % 2 == 0 ||
		((inside(x.num[0] % 128, { 1, 9, 17, 25, 33, 41, 49, 57, 65, 73, 81, 89, 97, 105, 113, 121 }) &&
		  ((u = x.isqrt(0)) * u).num == x.num))) {
		return 0;
	}
	int t = 5, s = 1;
	while (true)
	{
		int D = t * s;
		int j = jacobi(D, x);
		if (j == -1) break;
		if (j == 0)
		{
			integer ad = D < 0 ? integer(-(ll)D) : integer((ll)D);
			if (ad.absbigger(x, 0) || ad.num != x.num) return 0;
		}
		t += 2; s = -s;
	}
	std::vector<int>l = exponent(x + 1, 1);
	mont q; q.p = x; q.init(); u = q.f;
	integer v = u, d = q.in(t * s), qk = q.in((1 - t * s) / 4), q0 = qk, inv2 = q.in((x + 1) / 2);
	const int ls = l.size();
	for (int j = 0; j < l[ls - 1]; j++)
	{
		u = q.out(u * v);
		v = q.sub(q.out(v * v), q.add(qk, qk));
		qk = q.out(qk * qk);
	}
	for (int i = ls - 4; i > -1; i -= 2)
	{
		integer uu; std::swap(uu, u);
		u = q.out(inv2 * q.add(uu, v));
		v = q.out(q.add(q.out(d * uu), v) * inv2);
		qk = q.out(qk * q0);
		for (int j = 0; j < l[i + 1]; j++)
		{
			u = q.out(u * v);
			v = q.sub(q.out(v * v), q.add(qk, qk));
			qk = q.out(qk * qk);
		}
	}
	return !u.num.back();
}
*/
bool isprime(const integer& x)
{
	if (x.absbigger(integer(341550071728321LL), 1)) { return miller(x, { 2,3 }) && lucas(x); }
	return miller(x);
}

integer shanks_sqrt(const integer& a, const integer& p)
{
	int n = 2;
	while (jacobi(n, p) != -1) { n++; }
	integer t = p - 1;
	int e = t.ctz(); t.div2pow(e);
	mont q; q.p = p; q.init();
	int w = getw(t);
	integer y = q.pow_exponent(q.in(n), exponent(t, w), w), a0 = q.in(a),
	x = q.pow_exponent(a0, exponent((t - 1) / 2, w), w), b = q.out(a0 * q.out(x * x));
	x = q.out(a0 * x);
	while (b.num != q.f.num)
	{
		int m = 0;
		integer k = b;
		do
		{
			if (m == e - 1) { return 0; }
			k = q.out(k * k); m++;
		} while (k.num != q.f.num);
		k = y;
		for (int i = m + 1; i < e; i++)
		{
			k = q.out(k * k);
		}
		y = q.out(k * k), e = m, x = q.out(x * k), b = q.out(b * y);
	}
	return q.out(x);
}

int inv_fsp(int q, int p)
{
	int h=p-2,a = h & 1 ? q : 1;
	while (h >>= 1)
	{
		q = q * q % p;
		if (h & 1) { a = q * a % p; }
	}
	return a;
}

/* ========================= qsinit ========================= */

void qsinit(integer&d,const integer&n,std::vector<int>&prime,std::vector<int>&root,std::vector<uc>&logp,uc&bound,mont&q,int&m)
{
	d = n.isqrt(0);
	int B = pow(d.getlog() - 2, 1.67 + 0.106 *(n.getlog()/log(1<<28)+0.5));
	root.assign((B + B % 2) / 2, 1);
	for (int i = 1, a; 2 * (a = 2 * i * (i + 1)) <= B - 1; i++)
	{
		if (root[i])
		{
			for (int j = a; j < root.size(); j += 2 * i + 1) { root[j] = 0; }
		}
	}prime.push_back(2);
	for (int i = 1; i < root.size(); i++) { if (root[i] && jacobi(n, 2 * i + 1) == 1) { prime.push_back(2 * i + 1); } }
	root.clear();
	m = 1 << 15;
	for (int i = 1; i < prime.size(); i++)
	{
		int p = prime[i];
		logp.push_back(log(p)*3);
		root.push_back(shanks_sqrt(n, p).num[0]);
	}
	d = d * 14142 / (integer(m) * 10000);
	bound = (d.getlog() + 2 * log(m) - 13)*3;
	q.p = n; q.init();
}

/* ========================= qsgeta ========================= */

bool qsgeta(std::vector<int>& index, std::vector<int>& prime,std::vector<int>&inva,
			std::vector<int>&root,int&start,int&gap,std::vector<integer>&crtbase,integer&a,integer&d,integer&b)
{
	if (start > std::min((int)prime.size(), 500)) { start = std::min((int)prime.size() / 4, 30); }
	index.clear(); crtbase.clear();
	int i = start;
	integer tmp;tmp.num.push_back(prime[i]);
	do
	{
		index.push_back(i);
		i += gap + rand() % 8;
		if (i + 1 > prime.size())
		{
			gap++;
			if (gap > prime.size() / 10) { gap = 1; }
			start = std::min((int)prime.size() / 4, 30);
			return 0;
		}
		std::swap(a, tmp);
		tmp = a * prime[i];
	} while (d.absbigger(a * prime.back(), 0));
	ll j = (d / a).num[0];
	if (prime.size() > 200 && j < 10) { start++; return 0; }
	for (i = 2; i + 1 < prime.size() && prime[i] < j; i++);
	float low = (float)prime[i - 1] / j, high = (float)prime[i] / j;
	if (abs(1 - low) < abs(1 - high)) { i--; }
	for (j = 0; j < index.size() && index[j] != i; j++);
	if (j != index.size()) { start++; return 0; }
	a = a * prime[i];
	index.push_back(i);
	for (i = 0, b = 0; i < index.size(); i++)
	{
		integer p = prime[index[i]], mi = a / p, invi = inv_fsp((mi % p).num[0], p.num[0]), ti = (invi * root[index[i] - 1]) % p * mi % a;
		b = b + ti;
		crtbase.push_back(ti + ti);
	}b = b % a;
	for (int i = 0; i < root.size(); i++)
	{
		inva[i] = inv_fsp((a % prime[i + 1]).num[0], prime[i + 1]);
	}
	start++;
	return 1;
}

/* ========================= qsgetb ========================= */

bool qsgetb(int&cnt, std::vector<int>& index,std::vector<integer>&crtbase,integer&a,integer&b)
{
	cnt++;
	if (cnt + 1 > (1 << (index.size() - 1))) { return 0; }//只要a-b和b中一个
	int u = 1, pos = 0;
	while ((cnt & u) == 0) { u <<= 1; pos++; }
	u = cnt & (u << 1);
	integer& diff = crtbase[pos];
	if (!u) { diff.sign = -1; }
	else { diff.sign = 1; }
	b = (b + diff).mod_positive(a);
	return 1;
}

/* ========================= qsseive ========================= */

void qsseive(std::vector<int>&root,std::vector<int>&inva,std::vector<int>&prime,std::vector<uc>&logp,std::vector<uc>&pos,std::vector<uc>&neg,integer&b,int m)
{
	for (int i = 0; i < root.size(); i++)
	{
		int invai = inva[i]; if (!invai) { continue; }
		int p = prime[i + 1], h = (b % p).num[0];
		int x0 = (-h - root[i]) * invai % p;
		int x1 = (-h + root[i]) * invai % p;
		if (x0 < 0) { x0 += p; }if (x1 < 0) { x1 += p; }
		const uc lp = logp[i];
		for (int j = x0; j < m; j += p) { pos[j] += lp; }
		for (int j = x1; j < m; j += p) { pos[j] += lp; }
		for (int j = p - x0; j < m; j += p) { neg[j] += lp; }
		for (int j = p - x1; j < m; j += p) { neg[j] += lp; }
	}
}
// ============ factor / primepow / euler / mobius / primeroot / order / fib ============

integer factor(const integer& n, bool& pollard)//不质数幂
{
	if (n.num[0] % 2 == 0) { return 2; }
	integer g;
	auto check_lambda = [&g, &n]() -> bool {
		return (g.num.size() > 1 || g.num[0] > 1) && g.num != n.num;
	};
	int B = 1, ok = 0;
	if (pollard)
	{
		do
		{
			integer a(1), b(1), c(B), p(1);
			ll cnt = 0; bool go = 1;
			for (int step = 1; go; step <<= 1, a = b)
			{
				for (int i = 0; i < step && go; i++)
				{
					b = (b * b + c) % n;
					if (b.num == a.num)
					{
						g = gcd(p, n);
						go = false; break;
					}
					p = p * (a - b) % n;
					if (!p.num.back()) { return gcd(a - b, n); }
					if (++cnt % 50 == 0)
					{
						g = gcd(p, n);
						if (check_lambda()) { return g; }
						else if (ok++ > 1500) { go = false; }
					}
				}
			}
			B++;
		} while (ok < 1501 && !check_lambda());
		if (check_lambda()) { return g; }
		pollard = 0;
	}
	if (n.getlog()>120) { std::fputs("qs too big", stdout); exit(0); }
	//qs知乎学的,10^47之内保证不超过10s
	//11111111111111111111111111122332231111111111111117791这个需要20s,通过euler的参数l调用,不要直接调用factor
	mont q;
	std::vector<int>prime;
	std::vector<int>root;
	std::vector<uc>logp;
	struct equa
	{
		integer x, y;
		std::vector<unsigned long long>mask;
	public:
		equa() {};
		equa(int ns, int ps) { x.num.resize(ns), y.num.resize(ns), mask.resize(ps / 64 + (bool)(ps % 64 != 0)), x.sign = -1; }
	};
	std::vector<equa>smooth;
	std::unordered_map<int,equa>T;
	std::vector<int>index;
	std::vector<uc>pcnt;
	int ta = 0, tb = 0, tc = 0;uc bound;
	auto insert_lambda =
	[&q, &prime, &smooth,&n, &ok, &ta, &tb, &tc, &bound, &index, &pcnt,&T](const integer& x, integer y) -> integer {
		int  ps = prime.size();
		equa e; e.mask.assign(ps / 64 + (bool)(ps % 64 != 0), 0);
		int z = 0;
		integer p=0,res;
		for (; z < ps && (y.num.size() > 1 || y.num[0] > 1); z++)
		{
			p.num[0]=prime[z];
			integer q = integer::div_native<1>(y, p, res);
			int cnt = 0;
			while (!res.num.back())
			{
				cnt++;
				std::swap(y, q);
				q = integer::div_native<1>(y, p, res);
			}
			pcnt[z] = cnt;
		}
		if (y.num.size() > 1 || (y.num[0] > (Base >> 4))) { tb++; return 0; }
		int j = 0;
		if (y.num[0] > 1)
		{
			tb++;if(!miller(y.num[0],{2})){return 0;}
		}
		else { ta++; }
		e.x = q.in(x);
		int  c = 0, r, cend = e.mask.size() * 64;
		for (; z < ps; z++) { pcnt[z] = 0; }
		for (int i = 0; i < index.size(); i++) { pcnt[index[i]]++; }
		e.y = y.sign;
		for (int i = 0; i < pcnt.size(); i++)
		{
			int cnt = pcnt[i], j = cnt & 1, t = cnt >> 1;
			e.mask[i / 64] |= ((unsigned long long)j) << (i % 64);
			if (t) { e.y = e.y * power(prime[i], t); }
		}
		e.y%=n;
		if (y.sign < 0) { e.y = e.y + n; }
		if (y.num[0] > 1)
		{
			auto it=T.find(y.num[0]);
			if (it==T.end()) 
			{
				T.emplace(y.num[0],e);
				return 0;
			}
			equa& s = it->second;
			tc++;
			s.x.sign = 1; e.x = q.out(e.x * s.x); s.x.sign = y.num[0];
			e.y = (e.y * y.num[0]) * s.y;integer::div_native<0>(e.y,n,e.y);
			for (c = 0; c < cend; c += 64)
			{
				unsigned long long ei = e.mask[c / 64], si = s.mask[c / 64], u = ei & si;
				for (r = 0; r < ps - c && r < 64; r++, u >>= 1)
				{
					if (u & 1) { e.y = e.y * prime[c + r];integer::div_native<0>(e.y,n,e.y);}
				}
				e.mask[c / 64] ^= si;
			}
		}
		for (c = 0; c < cend && !e.mask[c / 64]; c += 64);
		unsigned long long bit;
		if (c < cend) { for (bit = e.mask[c / 64], r = 0; r < ps - c && r < 64 && !(bit & 1); r++, bit >>= 1); }
		int index;
		while ((index = c + r) < ps && smooth[index].x.sign > 0)
		{
			equa& s = smooth[index];
			e.x = q.out(e.x * s.x);
			int pre = c;
			e.y=e.y*s.y;integer::div_native<0>(e.y,n,e.y);
			for (; c < cend; c += 64)
			{
				unsigned long long ei = e.mask[c / 64], si = s.mask[c / 64], u = ei & si;
				for (r = 0; r < ps - c && r < 64; r++, u >>= 1)
				{
					if (u & 1)
					{
						e.y=e.y*prime[c+r];
						integer::div_native<0>(e.y,n,e.y);
					}
				}
				e.mask[c / 64] ^= si;
			}
			for (c = pre; c < cend && !e.mask[c / 64]; c += 64);
			if (c < cend) { for (bit = e.mask[c / 64], r = 0; r < ps - c && r < 64 && !(bit & 1); r++, bit >>= 1); }
		}
		if (index >= ps)
		{
			ok--;
			return gcd(q.out(e.x) + e.y, n);
		}
		smooth[index] = e;
		//std::cout << "\n    relation:" << ta + tc << " need:" << prime.size() << " |from " <<tb << " fail extract " << tc << " relation\n";
		const int level = 2;
		if (tb > (ta << (level + 1))) { bound ++; }if ((ta << level) > tb) { bound --; }//倾向于错误多些,快
		return 0;
	};
	int m;integer d;
	qsinit(d, n, prime, root, logp, bound, q,m);
	pcnt.resize(prime.size());
	smooth.assign(prime.size(), equa(n.num.size(), prime.size()));
	//flaw.assign(prime.size() << 2, equa(n.num.size(), prime.size()));
	T.reserve(prime.size()<<2);
	ok = 40;
	integer a, b; int start = 30, gap = 1;
	std::vector<integer>crtbase;
	std::vector<int>inva; inva.resize(root.size());
	int cnt = 0;
	std::vector<uc>pos(m,0), neg(m,0);
	while (ok > 0)
	{
		if (!qsgetb(cnt,index,crtbase,a,b)) { cnt = 0; while (!qsgeta(index,prime,inva,root,start,gap,crtbase,a,d,b));}
		integer c = (b * b - n) / a;
		qsseive(root, inva, prime, logp, pos, neg, b, m);
		for (int i = 0; i < m; i++)
		{
			if (pos[i] > bound)
			{
				g = insert_lambda(b + a * i, (a * ((ll)i * i) + b * (i << 1) + c));
				if (check_lambda()) { return g; }
			}pos[i] = 0;
			if (neg[i] > bound)
			{
				g = insert_lambda(b - a * i, (a * ((ll)i * i) - b * (i << 1) + c));
				if (check_lambda()) { return g; }
			}neg[i] = 0;
		}
	}
	std::fputs("factor", stdout); exit(0);//可能是输入质数幂(qs非法输入)，或者极小概率geta产生重复的a导致，或者ok正常耗尽
}

integer primepow(const integer& x)
{
	integer p;
	if (x.num[0] % 2 == 0) { p = 2; }
	else
	{
		int w = getw(x);
		std::vector<int>b = exponent(x, w);
		ll a = 2;
		mont q; q.p = x; q.init();
		do
		{
			p = gcd(q.out(q.pow_exponent(q.in(a), b, w)) - a, x);
			if (a++ > 100 || (p.num.size() == 1 && p.num[0] == 1)) { return 0; }
		} while (!isprime(p));
	}
	std::vector<integer> l; l.push_back(p);
	while (x.absbigger(p = p * p, 1))
	{
		l.push_back(p);
	}
	p = x;
	do
	{
		integer r;
		p = integer::divide(p, l.back(), r);
		if (r.num.back()) { return 0; }
		while (l.back().absbigger(p, 0))
		{
			if (l.size() == 1) { return p.num.size() == 1 && p.num[0] == 1 ? l[0] : 0; }
			l.pop_back();
		}
	} while (p.num.size() > 1 || p.num[0] > 1);
	return l[0];
}

integer euler(const integer& x, std::vector<integer>* l, bool p)
{
	if (x.num.size() == 1 && x.num[0] < 2) { return 1; }
	integer g = primepow(x);
	if (g.num.back()) { if (l) { l->push_back(g); }return x - x / g; }
	integer u = factor(x, p), v = x / u, n = u, m = v;
	integer k = g = gcd(u, v);
	while (g.num.size() > 1 || g.num[0] > 1)
	{
		u = u * g, v = v / g, g = gcd(u, v);
	}
	if (v.num.size() > 1 || v.num[0] > 1) { return euler(u, l, p) * euler(v, l, p); }
	u = m, v = n, g = k;
	while (g.num.size() > 1 || g.num[0] > 1)
	{
		u = u * g, v = v / g, g = gcd(u, v);
	}
	if (v.num.size() > 1 || v.num[0] > 1) { return euler(u, l, p) * euler(v, l, p); }
	return x / k * euler(k, l, p);
}

integer euler_(const integer&n,std::vector<integer>&l0)
{
	std::vector<integer>l;
	integer phi=euler(n,&l);
	for(int i=0;i<l.size();i++)
	{
		integer g=gcd(phi,l[i]);
		if(g.num.size()>1||g.num[0]>1)
		{
			l0.push_back(l[i]);
		}
	}
	for(int i=0;i<l.size();i++)
	{
		std::vector<integer>tmp;
		euler(l[i]-1,&tmp);
		for(auto&e:tmp)
		{
			int j=0;
			for(;j<l0.size()&&l0[j].num!=e.num;j++);
			if(j==l0.size()){l0.push_back(e);}
		}
	}
	return phi;
}

int mobius(const integer& x, bool p)
{
	if (x.num.size() == 1 && x.num[0] == 1) { return 1; }
	integer g = primepow(x);
	if (g.num.back()) { return x.num == g.num ? -1 : 0; }
	integer u = factor(x, p), v = x / u;
	g = gcd(u, v);
	if (g.num.size() > 1 || g.num[0] > 1) { return 0; }
	int a = mobius(u, p);
	return a ? a * mobius(v, p) : 0;
}

int primeroot(const integer& p,const std::vector<integer>*k0)
{
	if (p.num.size() == 1 && p.num[0] < 6) { return p.num[0] % 2 + 1; }
	std::vector<integer>k;
	integer x= p - 1;
	if(k0){k=*k0;}
	else{euler(x, &k);}
	std::vector<integer>l;
	while (l.size() < k.size())
	{
		int t = -1;
		for (int i = 0; i < k.size(); i++)
		{
			if (k[i].sign > 0 && (t == -1 || k[t].absbigger(k[i], 0))) { t = i; }
		}
		l.push_back(k[t]); k[t].sign = -1;
	}k.clear();
	for (auto& e : l) { k.push_back(x / e); }l.clear();
	l.push_back(k[0]);
	for (int i = 1; i < k.size(); i++)
	{
		l.push_back(k[i] - k[i - 1]);
	}
	mont q; q.p = p; q.init();
	for (int a = 2;; a++)
	{
		integer t = q.in(a), y = q.pow_binary(t, l[0]);
		int s = 0;
		while (y.num != q.f.num)
		{
			if (++s == l.size()) { return a; }
			y = q.out(y * q.pow_binary(t, l[s]));
		}
	}
}

integer order(const integer&a,const integer&n,integer phi,const std::vector<integer>&l0)
{
	integer g=gcd(a,n);
	if(g.num.size()>1||g.num[0]>1){return 0;}
	for(auto&e:l0)
	{
		integer r,next=integer::div_native<1>(phi,e,r);
		do
		{
			integer check=power(a,next,n);
			if(check.num.size()>1||check.num[0]>1){break;}
			std::swap(phi,next);
			next=integer::divide(phi,e,r);
		} while (r.num.back()==0);
	}
	return phi;
}

pairs fib(int n)
{
	pairs ans;
	if (n < 3)
	{
		ans.f = (n + 1) / 2, ans.s = (n + 2) / 2;
		return ans;
	}
	pairs  t = fib(n >> 1);
	integer a = t.f * t.f + t.s * t.s, b = t.f * (t.s + t.s - t.f);
	if (n & 1) { ans.f = a, ans.s = a + b; }
	else { ans.f = b, ans.s = a; }
	return ans;
}
// ============ indexcalculus / dlsolver + 收尾 ============

/* ========================= indexcalculus ========================= */

bool indexcalculus::smooth(integer tmp,std::vector<int>&right)
{
	right.clear();
	int j = 0, ps = prime.size();
	integer p=0,r;
	for (; j < ps && (tmp.num.size() > 1 || tmp.num[0] > 1); j++)
	{
		p.num[0]=prime[j];
		integer q = integer::div_native<1>(tmp, p, r);
		int cnt = 0;
		while (r.num.back() == 0)
		{
			cnt++;
			std::swap(tmp, q);
			q = integer::div_native<1>(tmp, p, r);
		}
		if (cnt) { right.push_back(j), right.push_back(cnt); }
	}
	return j < ps;
}

void indexcalculus::prepare()
{
	double lg = q.p.getlog();//lnp<42保证7s内
	if(lg<20||lg>55){std::fputs("indexcalculus reject", stdout);exit(0);}
	if(lg>40){
		std::printf("\nif mingw64 -O2,ic estimated init time :%g s\n", 0.1216* exp(0.2427 *lg) / 1000.0);
	}//   Performance models (-O2,empirical):
	int B=(15-lg*0.2)*pow(1.135,lg);
	bound=lg*4-10;
	flag.assign((B + B % 2) / 2, 1);
	for (int i = 1, a; 2 * (a = 2 * i * (i + 1)) <= B - 1; i++)
	{
		if (flag[i])
		{
			for (int j = a; j < flag.size(); j += 2 * i + 1) { flag[j] = 0; }
		}
	}prime.push_back(2);
	for (int i = 1; i < flag.size(); i++) { if (flag[i]) { prime.push_back(2 * i + 1); } }
	flag.resize(prime.size());
	for (int i = 0; i < prime.size(); i++) { flag[i] = inv_fsp((q.p % prime[i]).num[0], prime[i]); }
	logp.resize(prime.size());
	for (int i = 0; i < prime.size(); i++) { logp[i] = log(prime[i])*4; }
	m = 1 <<(12+q.p.num.size());
}


indexcalculus::indexcalculus(const integer& p0,int r0,const integer&cutoff)
//传入质数p0,原根r,系统计算logr(pi)mod ((p0-1)/cutoff)
//p-1的质因子不能太多,否则使用dlsolver
{
	q.p=p0,pp=(q.p-1)/cutoff;init(r0);
}

integer ax_by_pp(const integer&a,const integer&x,const integer&b,const integer&y,std::vector<i128>&ans,const integer&pp)
{
int la=a.num.size(),lx=x.num.size(),lb=b.num.size(),ly=y.num.size();
ans.assign(std::max(la+lx,lb+ly),0);
for(int i=0;i<la;i++) for(int j=0;j<lx;j++) ans[i+j]+=(i128)a.num[i]*x.num[j];
integer c;c.sign=a.sign*x.sign;
bool absadd=c.sign==b.sign*y.sign;
if(absadd){for(int i=0;i<lb;i++) for(int j=0;j<ly;j++) ans[i+j]+=(i128)b.num[i]*y.num[j];}
else{for(int i=0;i<lb;i++) for(int j=0;j<ly;j++) ans[i+j]-=(i128)b.num[i]*y.num[j];}
c.num.reserve(ans.size()+absadd);
i128 carry=0;
for(int i=0;i<(int)ans.size();i++){carry+=ans[i];c.num.push_back((ll)(carry&Bmask));carry>>=Blen;}
while(carry>0){c.num.push_back((ll)(carry&Bmask));carry>>=Blen;}
if(carry<0){c.num.back()-=Base;}
while(c.num.size()>1&&c.num.back()==0){c.num.pop_back();}
if(c.num.back()<0){
i128 k=1;
for(int i=0;i<(int)c.num.size();i++){k+=Bmask-c.num[i];c.num[i]=(ll)(k&Bmask);k>>=Blen;}
while(c.num.size()>1&&c.num.back()==0){c.num.pop_back();}
c.sign*=-1;
}
integer::div_native<0>(c,pp,c);
return c;
}

void indexcalculus::init(int r0)
{
	prepare();
	int ps = prime.size();
	struct equa
	{
	public:
		std::vector<integer>h;
		void clear(){for (auto& e : h) { e.num.resize(1),e.num[0]=0;}}
		equa(int ps, const integer& p){h.assign(ps + 1, p);clear();}
	};
	std::vector<equa>matrix;
	matrix.assign(ps, equa(ps, pp));
	std::vector<bool>need(ps, 1); int index = 0;
	std::vector<bool>needb(ps, 1); int indexb = 0, indexbb = 1, indexbbb = ps - 1;
	std::vector<int>left,right;
	int maxtry = 24*q.p.num.size()+20,ok=ps+40;
	equa a(ps, pp);std::vector<i128>ans;
	bool needr=1;
	auto insert_lambda = [&a,&needr,&matrix, &ps, &need, &index, &needb, &indexb, &indexbb, &indexbbb, &maxtry, &left,&right,&ok,&ans](const  integer& pp)->void {
		if(--ok<0){std::fputs("p-1 too many factors,use dlsolver", stdout);exit(0);}
		for (int i = 0; i < right.size(); i += 2)
		{
			a.h[right[i]]=right[i + 1];
		}
		for (int i = 0; i < left.size(); i++)
		{
			a.h[left[i]].addsmall(-1);
		}
		a.h[ps] = needr;needr=0;
		int first = 0;
		while (a.h[first].num.back() == 0 && first < ps) { first++; }
		while (index==ps?first <= indexbbb:(first < ps && !need[first]))
		{
			equa& b = matrix[first];
			if (needb[first])
			{
				integer x, y, g = euclid(a.h[first], b.h[first], x, y);
				if (g.num != b.h[first].num)
				{
					b.h[first] = g; g = gcd(pp, g);
					needb[first] = g.num.size() > 1 || g.num[0] > maxtry;
					for (int i = first + 1; i < ps + 1; i++)
					{
						//integer tmp= (a.h[i] * x + b.h[i] * y);
						//integer::div_native<0>(tmp,pp,tmp);
						//b.h[i] =tmp;
						b.h[i]=ax_by_pp(a.h[i],x,b.h[i],y,ans,pp);
					}
				}
				//if(!needb[first]){std::cout<<first<<" good\n";}
			}
			a.h[first].sign*=-1;
			for (int i = first + 1; i < ps + 1; i++)
			{
				//integer tmp=(a.h[i] * b.h[first] - b.h[i] * a.h[first]);
				//integer::div_native<0>(tmp,pp,tmp);
				//a.h[i] = tmp;
				a.h[i]=ax_by_pp(a.h[i],b.h[first],b.h[i],a.h[first],ans,pp);
			}
			a.h[first].sign*=-1;
			first++;
			while (a.h[first].num.back() == 0 && first < ps) { first++; }
		}
		if (first < ps&& index < ps)
		{
			need[first] = 0;
			integer g = gcd(pp, a.h[first]);
			needb[first] = g.num.size() > 1 || g.num[0] > maxtry;
			//if(!needb[first]){std::cout<<first<<" good\n";}
			for (int i = first; i < ps + 1; i++) { matrix[first].h[i] = a.h[i]; }
			for (; index < ps && !need[index]; index++);
		}
		for (; indexb < index && !needb[indexb]; indexb++);
		for (indexbb = indexb + 1; indexbb < index && !needb[indexbb]; indexbb++);
		for (; indexbbb > indexb + 1 && !needb[indexbbb]; indexbbb--);
		a.clear();
	};
	if(smooth(r0,right)){insert_lambda(pp);needr=0;}
	std::vector<uc>pos(m,0); int start = 0;
	while (indexb < ps)
	{
		//std::cout<<indexb<<" "<<" "<<index<<" "<<ps<<"\n";
		left.clear();
		ll h = prime[indexb]; left.push_back(indexb);
		if (index < ps) { h = h * prime[index]; left.push_back(index); }
		else if (indexbb < index) { h = h * prime[indexbb]; left.push_back(indexbb); }
		integer u = needr?h*r0:h; start = (start + 1) % ps;
		for (int j = 0, i = start; j < 3; j++)
		{
			u = u * prime[i];
			left.push_back(i);
			i = (i + 1 + rand() % 8) % ps;
		}
		for (int i = 0; i < ps; i++)
		{
			int pi = prime[i];
			for (int j = pi - ((ll)flag[i] * (u % pi).num[0] % pi); j < m; j += pi) { pos[j] += logp[i]; }
		}
		for (int i = 1; i < m; i++)
		{
			if (pos[i] > bound&&smooth(u + q.p * i,right)) 
			{ 
				insert_lambda(pp);
				if(indexb==ps){break;}
			}
			pos[i] = 0;
		}
	}
	q.init();
	integer cutoff=(q.p-1)/pp;pr=r0;
	integer r=q.pow_binary(q.in(r0),cutoff);
	dlogp.assign(ps, pp);
	for (int i = ps - 1; i > -1; i--)
	{
		integer tmp = matrix[i].h[ps];
		for (int j = ps - 1; j > i; j--)
		{
			tmp = tmp - dlogp[j] * matrix[i].h[j];
		}
		integer end = q.pow_binary(q.in(prime[i]),cutoff),s,t,g =euclid(pp, matrix[i].h[i],s,t), ppp = pp / g;
		tmp = ((tmp / g) *t).mod_positive(ppp);
		s = q.pow_binary(r, tmp), t = q.out(q.pow_binary(r, ppp - tmp) * s);
		int cnt = 0;
		while (cnt<g.num[0]-1&&s.num != end.num)
		{
			s = q.out(s * t); cnt++;
		}
		dlogp[i] = tmp + ppp * cnt;
		//if(q.pow_binary(r,dlogp[i]).num!=end.num){std::cout<<"bad";exit(0);}
	}
}

integer indexcalculus::dlogr(const integer& x)//不要传0
{
	std::vector<int>right;
	integer x0=x.mod_positive(q.p);
	if(smooth(x0,right))
	{
		integer tmp = 0;
		for (int j = 0; j < right.size(); j += 2)
		{
			tmp = tmp + dlogp[right[j]] * right[j + 1];
		}
		return  tmp.mod_positive(pp);
	}
	int cnt=1;
	std::vector<uc>pos(m, 0);
	while(1)
	{
		x0=(x0*pr)%q.p;
		for (int i = 0; i < prime.size(); i++)
		{
			int pi = prime[i];
			for (int j = pi - ((ll)flag[i] * (x0 % pi).num[0] % pi); j < m; j += pi) { pos[j] += logp[i]; }
		}
		for (int i = 1; i < m; i++)
		{
			if (pos[i] > bound && smooth(x0 + q.p * i,right))
			{
				integer tmp = cnt;tmp.sign=-1;
				for (int j = 0; j < right.size(); j += 2)
				{
					tmp = tmp + dlogp[right[j]] * right[j + 1];
				}
				return  tmp.mod_positive(pp);
			}
			pos[i] = 0;
		}cnt++;
	}
}

ll dlsolver::bsgs(const integer& a, const integer& b, int m)
{
    if (b.num == ic.q.f.num) return 0;
    if (a.num == b.num) return 1;

    integer c = ic.q.pow_binary(a, m);

    // key = num[0]，value = 所有该 num[0] 下的 j
    std::unordered_map<int, std::vector<int>> T;
    T.reserve(m);

    integer now = c;
    for (int j = 0; j < m; ++j) {
        T[now.num[0]].push_back(j);      // 同 key 追加，不覆盖
        now = ic.q.out(now * c);
    }

    // giant step
    integer now2 = b;
    for (int i = 0; i < m; ++i) {
        auto it = T.find(now2.num[0]);
        if (it != T.end()) {
            for (int j : it->second) {              // 遍历桶内所有 j
                if (ic.q.pow_binary(c, j + 1).num == now2.num) {   // 完整值验证
                    return (ll)(j + 1) * m - i;                 // 按你原返回式
                }
            }
        }
        now2 = ic.q.out(now2 * a);              // 你原代码是 *a
    }
    std::fputs("bsgs", stdout); exit(0);
}

integer dlsolver::hellman(const integer&a,const integer&b)
{
	std::vector<ll>s;
	integer a0=ic.q.pow_binary(ic.q.in(a),ic.pp),b0=ic.q.pow_binary(ic.q.in(b),ic.pp),o=ord(a0,&s);
	integer u=0,v=1;
	for(int i=0;i<s.size();i+=2)
	{   
		int ei=s[i+1];
		integer  pi=s[i],w=power(pi,ei),unit=ic.q.pow_binary(a0,o/pi);
		integer h=0,basep=1;
		int m=sqrt(s[i])+1;
		for(int j=0;j<ei;j++)
		{
			integer f=ic.q.pow_binary(a0,h);
			f=ic.q.pow_binary(f,ic.q.p-2);
			f=ic.q.out(f*b0);
			ll ans=bsgs(unit,ic.q.pow_binary(f,o/power(pi,j+1)),m);
			h=basep*ans+h;
			basep=basep*pi;
		}
		u=u+v*(inv(v,w)*(h-u)%w);
		v=v*w;
	}
	return u.mod_positive(o);
}

dlsolver::dlsolver(integer p)
{
	integer small;
	double plog=p.getlog();
	if(plog>log((ll)1<<56))
	{
		ll  h=1000000000000;
		double t=0.1216* exp(0.2427 *plog) / 1000.0;
		if(t<2.4){h/=10;}
		if(t<1){h/=10;}
		small=h;
	}
	else{small=1000000;}
	ic.q.p=p;p.addsmall(-1);
	std::vector<integer>k;
	euler(p,&k);
	for(auto&e:k)
	{
		if(small.absbigger(e,0))
		{
			int cnt=0;
			integer r,q=integer::div_native<1>(p,e,r);
			do
			{
				std::swap(p,q);
				q=integer::div_native<1>(p,e,r);cnt++;
			}while(r.num.back()==0);
			l.push_back(e.toi128());l.push_back(cnt);
		}
	}
	ic.pp=p;
	if(p.num.size()>1||p.num[0]>1)
	{
		ic.init(primeroot(ic.q.p,&k));
	}
	else{ic.q.init();}
}

integer dlsolver::ord(const integer&a,std::vector<ll>*s)
{
	integer a0=s?a:ic.q.in(a),o=s?(ic.q.p-1)/ic.pp:ic.q.p-1;
	for(int i=0;i<l.size();i+=2)
	{
		int cnt=0;
		integer e=l[i],r,next=integer::div_native<1>(o,e,r);
		do
		{
			if(ic.q.pow_binary(a0,next).num!=ic.q.f.num){break;}
			std::swap(o,next);
			next=integer::divide(o,e,r);cnt++;
		} while (r.num.back()==0);
		if(s&&cnt!=l[i+1]){s->push_back(l[i]),s->push_back(l[i+1]-cnt);}
	}
	return o;
}

integer dlsolver::dlogp(const integer&a,const integer&b)
{
	if(ic.q.pow_binary(ic.q.in(b),ord(a)).num!=ic.q.f.num){return -1;}
	if(ic.prime.empty()){return hellman(a,b);}
	integer A=ic.dlogr(a),B=ic.dlogr(b),g=gcd(A,ic.pp);
	integer r,q=integer::div_native<1>(B,g,r);
	if(r.num.back()){return -1;}
	integer ans=q*inv(A/g,ic.pp/g)%ic.pp;
	if(!l.empty())
	{
		integer cutoff=(ic.q.p-1)/ic.pp;
		return ans+(inv(ic.pp,cutoff)*(hellman(a,b)-ans)).mod_positive(cutoff)*ic.pp;
	}
	return ans;
}
#endif


// ===== fudian section =====
#if fudian>0
integer floatb::floatbtmp;
int floatb::fblen=500;
// ---- floatb::expr::getinfo ----
void floatb::expr::getinfo(int& guard)
{
    if (op == POW || op == ROOT) { guard += 3; return; }
    if (op == LEAF) { return; }

    guard += 2;
    l->getinfo(guard);
    r->getinfo(guard);

    infomation left = l->info, right = r->info;
    int& lowexp = info.lowexp, &length = info.length;

    if (op == ADD || op == SUB)
    {
        lowexp = std::max(left.lowexp, right.lowexp);
        length = std::max(left.lowexp + left.length, right.lowexp + right.length) - lowexp;
    }
    else if (op == MUL)
    {
        length = std::min(left.length, right.length);
        lowexp = left.lowexp + left.length + right.lowexp + right.length - length;
    }
    else // DIV
    {
        length = std::min(left.length, right.length);
        lowexp = left.lowexp + left.length - right.lowexp - right.length - length;
    }
}

// ---- floatb::expr::setinfo ----
void floatb::expr::setinfo()
{
    if (op == LEAF || op == POW || op == ROOT) { return; }

    if (op == ADD || op == SUB)
    {
        if (l->info.lowexp < info.lowexp)
        {
            l->info.length += l->info.lowexp - info.lowexp;
            l->info.lowexp = info.lowexp;
        }
        if (r->info.lowexp < info.lowexp)
        {
            r->info.length += r->info.lowexp - info.lowexp;
            r->info.lowexp = info.lowexp;
        }
    }
    else // MUL, DIV
    {
        if (l->info.length > info.length)
        {
            l->info.lowexp += l->info.length - info.length;
            l->info.length = info.length;
        }
        if (r->info.length > info.length)
        {
            r->info.lowexp += r->info.length - info.length;
            r->info.length = info.length;
        }
    }
    l->setinfo();
    r->setinfo();
}

// ---- floatb::expr::cal ----
floatb floatb::expr::cal(int guard) const
{
    int lowexp = info.lowexp - guard, length = info.length + guard;

    if (op == LEAF) { return *leaf; }
    if (op == POW)  { return leaf->calpower(extra, length); }
    if (op == ROOT) { return leaf->calroot(extra, length); }
    if (op == ADD)  { return addorsub(l->cal(guard), r->cal(guard), 1, lowexp); }
    if (op == SUB)  { return addorsub(l->cal(guard), r->cal(guard), 0, lowexp); }
    if (op == MUL)  { return l->cal(guard).multiply(r->cal(guard), length); }
    return l->cal(guard).divide(r->cal(guard), length);
}

// ---- floatb::expr::destroy ----
void floatb::expr::destroy()
{
    if (l) { l->destroy(); delete l; }
    if (r) { r->destroy(); delete r; }
}

// ---- 四个 operator（顺带移出，因为它们要 new expr） ----
floatb::expr floatb::expr::operator+(const expr& b) const
{
    expr now; now.op = ADD;
    now.l = new expr(*this), now.r = new expr(b);
    return now;
}
floatb::expr floatb::expr::operator-(const expr& b) const
{
    expr now; now.op = SUB;
    now.l = new expr(*this), now.r = new expr(b);
    return now;
}
floatb::expr floatb::expr::operator*(const expr& b) const
{
    expr now; now.op = MUL;
    now.l = new expr(*this), now.r = new expr(b);
    return now;
}
floatb::expr floatb::expr::operator/(const expr& b) const
{
    expr now; now.op = DIV;
    now.l = new expr(*this), now.r = new expr(b);
    return now;
}

// ---- operator floatb ----
floatb::expr::operator floatb()
{
    int guard = 2;
    getinfo(guard);
    setinfo();
    floatb ans = cal(guard);
    destroy();
    return ans;
}


void floatb::foldzero()
{
	int ns=NUM.num.size();
	if(!NUM.num.back()){LOW=ns-1,ZERO=0;return;}
    while (LOW + 1 < ns&& NUM.num[LOW] == 0) { LOW++, ZERO++; }
}

void floatb::clear(int lowexp)
{
	int gap=lowexp-EXP;
	if(gap<1){}
	if(gap>=validlength()){NUM=integer(0);LOW=ZERO=0;}
	else if(gap>ZERO)
	{
		gap-=ZERO;ZERO=0;
		NUM.div2pow(Blen*(gap+LOW));
		LOW=0;
	}
	else{ZERO-=gap;}
	EXP=lowexp;
	foldzero();
}

double floatb::getlog() const
{
    int l = (int)NUM.num.size() - LOW;
    if (l == 1) { return log(NUM.num.back()) + (ZERO + EXP) * logBase; }
    return log((double)NUM.num.back() * Base + NUM.num[NUM.num.size() - 2])
           + (l - 2 + ZERO + EXP) * logBase;
}

int floatb::validlength() const
{
    return (int)NUM.num.size() - LOW + ZERO;
}

void floatb::setvalidlength(int l)
{
    int gap = validlength() - l;
    EXP += gap;
    if (ZERO > gap) { ZERO -= gap; }
    else { gap -= ZERO, ZERO = 0; LOW += gap;}
    if (LOW >= NUM.num.size()) { std::fputs("setvalidlength", stdout); exit(0); }//l>0就到不了这里
	foldzero();
}

floatb& floatb::operator=(const floatb& other)
{
    if (this == &other) return *this;
    NUM  = integer(other.getview());
    LOW  = 0;
    ZERO = other.ZERO;
    EXP  = other.EXP;
    return *this;
}

floatb::expr floatb::operator+(const expr& b) const
{
    return (floatb::expr)*this + b;
}
floatb::expr floatb::operator-(const expr& b) const
{
    return (floatb::expr)*this - b;
}
floatb::expr floatb::operator*(const expr& b) const
{
    return (floatb::expr)*this * b;
}
floatb::expr floatb::operator/(const expr& b) const
{
    return (floatb::expr)*this / b;
}

integer::view floatb::getview() const
{
    return integer::view(NUM.num.data(), LOW, NUM.num.size() - 1, NUM.sign);
}

integer::view floatb::leftshiftview(int&zero,int leftshift) const
{
	integer::view a=getview();
	if(leftshift>ZERO){leftshift-=ZERO;zero=0;return integer::view(a,leftshift);}
	else{zero=ZERO-leftshift;leftshift=0;return a;}
}

integer::view floatb::clearview(int&zero,int&exp,int l) const//丢弃指数小于l后的视图
{
	integer::view a=getview();
	int aexp=EXP,azero=ZERO;
	if(aexp>=l){zero=azero,exp=aexp;return a;}
	exp=l;
	if(aexp+azero>=l){zero=azero-l+aexp;return a;}
	if(aexp+azero+a.len>l){zero=0;return integer::view(a,l-aexp-azero);}
	zero=-1;return a;
}

floatb floatb::from(int validlen)const
{
	floatb b;
	int l=validlength();
	if(validlen>l)
	{
		b=*this;
		b.setvalidlength(validlen);
		return b;
	}
	int gap=l-validlen;
	b.NUM=leftshiftview(b.ZERO,gap);
	b.EXP=EXP+gap;
	b.foldzero();
	return b;
}

floatb floatb::addorsub(const floatb& a, const floatb& b, bool add,int l)//进一步舍弃结果exp<l的部分
{
	if(l<a.EXP){l=a.EXP;}
	if(l<b.EXP){l=b.EXP;}
	int azero,bzero,aexp,bexp;
    integer::view aview = a.clearview(azero,aexp,l), bview = b.clearview(bzero,bexp,l);
	floatb ans;
	bool asmall=azero==-1,bsmall=bzero==-1;
	if(asmall)
	{
		if(bsmall){ans.EXP=l,ans.NUM=0;return ans;}
		ans.EXP=bexp;ans.ZERO=bzero;
		ans.NUM=bview;
		ans.NUM.sign*=add?1:-1;
		return ans;
	}
	if(bsmall){ans.NUM=aview;ans.EXP=aexp;ans.ZERO=azero;return ans;}
	int change=1;
	if(aexp<bexp){std::swap(aview,bview);std::swap(aexp,bexp);std::swap(azero,bzero);if(!add){change*=-1;}}
	const bool absadd=(aview.sign==bview.sign)==add;
	int gap=aexp-bexp;
	if(gap>=bview.len+bzero){ans.ZERO=azero;ans.EXP=aexp;ans.NUM=aview;ans.NUM.sign*=change;return ans;}
	if(bzero>gap){bzero-=gap;}
	else{gap-=bzero;bzero=0;bview=integer::view(bview,gap);}
	if(azero+aview.len<bzero+bview.len){std::swap(aview,bview);std::swap(azero,bzero);if(!add){change*=-1;}}
	ans.ZERO=std::min(azero,bzero);
	ans.EXP=aexp;
	ans.NUM.num.reserve(azero-ans.ZERO+aview.len+absadd);
	ans.NUM.num.assign(azero-ans.ZERO,0);
	for(int i=0;i<aview.len;i++){ans.NUM.num.push_back(aview.ptr[i]);}
	ans.NUM.sign=aview.sign*change;
    if(absadd)
	{
		ans.NUM.num.push_back(0);
		ans.NUM.shiftadd(bview,bzero-ans.ZERO);
	}
	else if(integer::abssub(ans.NUM.num.data(),ans.NUM.num.size(),bview.ptr,bview.len,bzero-ans.ZERO)<0){ans.NUM.sign*=-1;}
	while(ans.NUM.num.size()>1&&ans.NUM.num.back()==0){ans.NUM.num.pop_back();}
	ans.foldzero();
	return ans;
}

void floatb::quotient(const integer::view& a, const integer::view& b,int l,int azero,int  bzero, integer& ans)
{
    int m = 1; u128 t = b.ptr[b.len - 1];
    while ((t << m) < (u128)Base) { m++; }
    m -= 1;
    int m_5 = m + 5;
    u128 bb = ((u128)b.ptr[b.len - 1] << m_5)
           + (((u128)b.ptr[b.len - 2] << m) >> (Blen - 5));
    const u128 bbinv = (u128)(-1) / bb;   // reciprocal of the fixed divisor
    floatbtmp.num.reserve(a.len +azero+1);
	floatbtmp.num.assign(azero,0);
	for(int i=0;i<a.len;i++){floatbtmp.num.push_back(a.ptr[i]);}
    floatbtmp.num.push_back(0);
    int ln,w=l-b.len-bzero-1;
	if(w>-2){std::fputs("quotient request out of range", stdout);exit(0);}
    for (;(t =(ln = floatbtmp.num.size())+w) > 0&&ln>2; floatbtmp.num.pop_back())
    {
        u128 ibnum = ((((u128)floatbtmp.num.back() << Blen) + floatbtmp.num[ln - 2]) << m_5)
                + (((u128)floatbtmp.num[ln - 3] << m) >> (Blen - 5));
        u128 ibrem;
        ll q = std::min((ll)ib_divrem_preinv(ibnum, bb, bbinv, &ibrem), Bmask);
        if (!q) { continue; }
        ll* start = floatbtmp.num.data();
        i128 k = 0;
        int end = ln-1, gap = b.len - end,istart=std::max(0,-gap);
        for (int i =istart; i < end; i++)
        {
            k += (i128)start[i] - (i128)b.ptr[i + gap] * q;
            start[i] = (ll)(k & Bmask);
            k >>= Blen;
        }
        start[end] += (ll)k;
        int top = end;
        while (top > -1 && start[top] == 0) { top--; }
        if (top > -1 && start[top] < 0)
        {
            ll carry = 0;
            for (int i = istart; i < end; i++)
            {
                carry += start[i] + b.ptr[i + gap];
                start[i] = carry & Bmask;
                carry >>= Blen;
            }
            q--;
        }
        ans.num[t] = q;
    }//t不一定0,但是外部截断低位不需要
}

integer floatb::div_native(const integer::view& a, const integer::view& b,int l,int azero,int  bzero)
{
	integer ans;
	ans.num.resize(l+1);
    if (b.len == 1)
    {
        u128 n = b.ptr[0], now = 0;
        const u128 ninv = (u128)(-1) / n;
		int i=a.len-1,gap=azero+l-bzero,end=-gap-1;
        for (int end1=std::max(-1,end); i >end1; i--)
        {
            now = (now << Blen) + a.ptr[i];
            { u128 rem_; u128 q_ = ib_divrem_preinv(now, n, ninv, &rem_); ans.num[i+gap] = (ll)q_; now = rem_; }
        }
		for (;i >end&&now; i--)
        {
            now<<=Blen;
            { u128 rem_; u128 q_ = ib_divrem_preinv(now, n, ninv, &rem_); ans.num[i+gap] = (ll)q_; now = rem_; }
        }
    }
	else{quotient(a, b,l,azero+1,bzero+1,ans);}//+1,关于末位t截断的偏移
    ans.sign = a.sign * b.sign;
    while (ans.num.size() > 1 && ans.num.back() == 0) { ans.num.pop_back(); }
	return ans;
}

integer floatb::divide_core(const integer::view& a, const integer::view& b,int l,int azero,int  bzero)
{
	if(a.len+azero!=b.len+bzero||l>b.len+bzero){std::fputs("divide_core", stdout);exit(0);}
	if(a.ptr[a.len-1]==0){return 0;}
	if((l>400&&b.len>8)||(l>192&&b.len>13)||(l>104&&b.len>24)||(l>96&&b.len>27))
	{
		int n=azero+l;
		if(n>bzero)
		{
			n-=bzero;
			floatbtmp.num.reserve(n+a.len);
			floatbtmp.num.assign(n,0);
			for(int i=0;i<a.len;i++){floatbtmp.num.push_back(a.ptr[i]);}
			floatbtmp.sign=a.sign;
			return integer::div_newton(floatbtmp,b,floatbtmp,3);
		}
		else
		{
			//a*base^n/(b*base^bzero)=(a/base^(bzero-n))/b,先截断低位再除b不改变整数商
			bzero-=n;
			floatbtmp=integer::view(a,bzero);
			return integer::div_newton(floatbtmp,b,floatbtmp,3);
		}
	}
	else
	{
		return div_native(a,b,l,azero,bzero);
	}
}
//不检查指数的mul,div溢出
floatb floatb::multiply(const floatb& b,int l) const//尝试结果validlehgth=l
{
	integer::view aview = getview(), bview = b.getview();
	int azero=ZERO,bzero=b.ZERO,la = aview.len+azero, lb = bview.len+bzero;
	if(l>la){l=la;}
	if(l>lb){l=lb;}
	if(l<1){l=1;}
	floatb ans;ans.EXP=EXP+b.EXP;
	int gap=la-l;
	if(gap>0){aview=leftshiftview(azero,gap);ans.EXP+=gap;}
	gap=lb-l;
	if(gap>0){bview=b.leftshiftview(bzero,gap);ans.EXP+=gap;}
	ans.EXP+=azero+bzero;
	ans.NUM = integer::shiftmul(aview,bview,l+ 2, ans.EXP);
    ans.setvalidlength(l);
	return ans;
}

floatb floatb::divide(const floatb& b,int l) const//尝试NUM层面a*base^(l+flag)/b,尝试结果validlehgth=l
{
	if(!b.NUM.num.back()){std::fputs("floatbdiv0", stdout);exit(0);}
	integer::view aview = getview(), bview = b.getview();
	int azero=ZERO,bzero=b.ZERO,la = aview.len+azero, lb = bview.len+bzero;
	if(l>la){l=la;}
	if(l>lb){l=lb;}
	if(l<1){l=1;}
	floatb ans;
	ans.EXP=EXP-b.EXP-l;
	int gap=la-l;
	if(gap>0){aview=leftshiftview(azero,gap);ans.EXP+=gap;}
	gap=lb-l;
	if(gap>0){bview=b.leftshiftview(bzero,gap);ans.EXP-=gap;}
	bool flag=NUM.num.back()<=b.NUM.num.back()&&(bview.len>1);
	//当走quotient路时自动截断t低位
	//a*base^l/b如果商l+1位，quotient部分zero+1已经足够,否则进一步zero++,l++
	ans.EXP-=flag;
	ans.NUM=divide_core(aview,bview,l+flag,azero+flag,bzero+flag);
	ans.setvalidlength(l);
	return ans;
}
integer floatb::intdiv(const floatb&b,floatb&r,bool wantq)const
{
	if(b.validlength()+b.EXP<=EXP){std::fputs("intdiv", stdout);exit(0);}
	if(validlength()+EXP<=b.EXP){r=*this;return 0;}
	int gap=EXP-b.EXP;
	integer::view aview=getview(),bview=b.getview();
	int azero,bzero;
	//std::cout<<gap<<" "<<validlength()<<" "<<b.validlength()<<"\n";
	if(gap>0){aview=getview(),bview=b.leftshiftview(bzero,gap),azero=ZERO;}
	else{bview=b.getview(),aview=leftshiftview(azero,-gap),bzero=b.ZERO;}
	r.ZERO=std::min(azero,bzero);
	r.EXP=std::max(EXP,b.EXP);
	azero-=r.ZERO,bzero-=r.ZERO;
	int la=aview.len+azero,lb=bview.len+bzero;
	gap=la-lb;
	if(gap<0){r=*this;return 0;}
	r.NUM.num.reserve(la+1);
	r.NUM.num.assign(azero,0);
	for(int i=0;i<aview.len;i++){r.NUM.num.push_back(aview.ptr[i]);}
	r.NUM.sign=NUM.sign;
	integer bb;
	bb.num.reserve(lb);
	bb.num.assign(bzero,0);
	for(int i=0;i<bview.len;i++){bb.num.push_back(bview.ptr[i]);}
	bb.sign=b.NUM.sign;
	integer q=integer::divide(r.NUM,bb,r.NUM,wantq);
	r.foldzero();
	return q;
}

floatb floatb::calpower(int n,int l)const
{
	bool notzero=NUM.num.back();
	floatb c=integer(notzero);
	if(!notzero){c.EXP=EXP*n;return c;}
	int l0=validlength();
	if(l>l0){l=l0;}
	if(l<1){l=1;}
	bool flag=!n;
	c.setvalidlength(l+=(!flag));
	if(flag){return c;}
	floatb a=from(l);
	bool neg=n<0;
	if(neg){n=-n;}
	floatb ans=n&1?a:c;
	while (n >>= 1)
	{
		a = a.multiply(a,l);
		if (n & 1) { ans = ans.multiply(a,l); }
	}
	if(neg){ans=c.divide(ans);}
	ans.setvalidlength(--l);
	return ans;
}


floatb floatb::calroot(int n,int l)const
{
	bool notzero=NUM.num.back();
	floatb c=integer(notzero);
	if(!notzero){c.EXP=EXP/n;return c;}
	int l0=validlength();
	if(l>l0){l=l0;}
	if(l<1){l=1;}
	c.setvalidlength(l);
	if(!n){return c;}
	floatb a;
	if(n<0){a=c.divide(*this,l);n=-n;}
	else{a=*this;}
	a.setvalidlength(l);
	if(n==1){return a;}
	ll t=(ll)l*n,gap=(t-l)*Blen,h=(n-(gap-(ll)a.EXP*Blen)%n)%n;
	if(t>1e9){std::fputs("calroot", stdout);exit(0);}//validlenth()*n要在int一定余量以内,否则integer::root内部参数溢出,超高精度开超大次根用floatb自己写牛顿迭代
	gap+=h;
	floatbtmp=a.getview();
	//std::cout<<floatbtmp.num.size()<<"\n";
	ll diff=gap+a.ZERO*Blen;
	ll mindiff=(l*2+10-(int)floatbtmp.num.size())*Blen+diff%Blen;
	int hiddenzero;
	if(diff>mindiff){floatbtmp.mul2pow(mindiff);hiddenzero=(diff-mindiff)/Blen;}
	else{floatbtmp.mul2pow(diff);hiddenzero=0;}
	a.NUM=floatbtmp.root(n,0,hiddenzero);
	ll aexp2=(a.EXP*Blen-gap)/n;
	int aexp=aexp2/Blen,v=aexp2%Blen;
	if(v<0){v+=Blen,aexp--;}
	if(v){a.NUM.mul2pow(v);}
	a.EXP=aexp;
	a.ZERO=0;
	a.LOW=0;
	a.setvalidlength(l);
	return a;
}

integer floatb::stringtob60(const std::string&s,int&e1)
{
	integer tmp;
	int i=s.size()-1,end=std::max(-1,i-11);
	while(i>end&&s[i]!='e'){i--;}if(i==end){i=s.size();}
	int j=0;
	for(;j<i&&s[j]!='.';j++);if(j==i){j=-1;}
	e1=j>-1?-(i-j-1):0;
	if(i+1<s.size()){e1+=std::stoi(s.substr(i+1));}
	int l = 0;
	if (s[0] == '-') { l = 1; tmp.sign = -1; }
	int k=i-18;
	for (; k> j&&k>l; k -= 18)
	{
		ll a = s[k] - 48;
		for (int t = 1; t < 18; t++)
		{
			a *= 10;
			a += s[k + t] - 48;
		}
		tmp.num.push_back(a);
	}
	if(k>l)
	{
		k--;
		ll a =s[k] - 48;
		int t=1;
		for (; t < j-k; t++)
		{
			a *= 10;
			a += s[k + t] - 48;
		}
		for (t++; t <19; t++)
		{
			a *= 10;
			a += s[k + t] - 48;
		}
		tmp.num.push_back(a);
		k-=18;
	}
	for (; k> l; k -= 18)
	{
		ll a = s[k] - 48;
		for (int t = 1; t < 18; t++)
		{
			a *= 10;
			a += s[k + t] - 48;
		}
		tmp.num.push_back(a);
	}
	k += 18;
	ll a = 0;
	for (; l < k; l++)
	{
		if(l==j){continue;}
		a *= 10;
		a += s[l] - 48;
	}
	if (a || tmp.num.empty()) { tmp.num.push_back(a); }
	//for(auto&e:tmp.num){std::cout<<e<<" ";}std::cout<<"\n"<<exp*8<<"\n";
	tmp.e18tob60();
	return tmp;
}
floatb::floatb(const std::string&s)
{
	int e1;
	floatb tmp=stringtob60(s,e1);
	int l=std::max(fblen,(int)tmp.NUM.num.size());
	tmp.setvalidlength(l);
	floatb h(10,l);
	if(e1>0){*this=h.calpower(e1,l).multiply(tmp,l);}
	else{*this=tmp.divide(h.calpower(-e1,l),l);}
}

void floatb::get()
{
	std::string s;
	ib_read_token(s);
	*this=floatb(s);
}

std::string floatb::tostring(int m) const//有一定误差
{
	if(!NUM.num.back())
	{
		std::string s;s.reserve(20);
		s.push_back('0');
		s.push_back('e');
		int h=EXP*logBase/log(10)+0.5;
		s+=std::to_string(h);
		return s;
	}
	int l0=validlength();//如果l0太小打印不精确
	if (m > l0 || m < 1) { m = l0; }
	if(m<5)
	{
		if(l0<5)
		{
			floatb tmp=*this;
			tmp.setvalidlength(5);
			return tmp.tostring();
		}
		m=5;
	}
	int endexp=l0-m+EXP;
	int n = abs(endexp) * (logBase / log(e18));
    const bool flag = endexp < 0;
	floatb h=integer(e18);h.setvalidlength(m);
	if (flag) { n-=(n!=0);h=multiply(h.calpower(n,m),m); }
	else { n++;h=divide(h.calpower(n,m),m);}
	if(h.EXP>0){std::fputs("tostring", stdout);exit(0);}
	int hzero;
	integer::view hview=h.leftshiftview(hzero,-h.EXP);
	integer ans;
	ans.num.reserve(hzero+hview.len);
	ans.num.assign(hzero,0);
	for(int i=0;i<hview.len;i++){ans.num.push_back(hview.ptr[i]);}
	ans.sign=NUM.sign;
	return ans.tostring(m, flag ? -n : n);
}

void floatb::print(bool stdendl, int m) const
{
    std::fputs(tostring(m).c_str(), stdout);
    if (stdendl) { std::fputc('\n', stdout); }
    else { std::fputc(' ', stdout); }
}
bool floatb::absbigger(const floatb&b,bool  equal)const
{
	int gap=validlength()+EXP-b.validlength()-b.EXP;
	if(gap){return gap>0;}
	integer::view  av=getview(),bv=b.getview();
	gap=bv.len-av.len;
	int i=av.len-1,end=std::max(-1,-gap-1);
	for(;i>end&&av.ptr[i]==bv.ptr[i+gap];i--);
	if(i==end){if(av.len>bv.len){return 1;}return equal;}
	return av.ptr[i]>bv.ptr[i+gap];
}
floatb::expr fpow(const floatb& a, int n)
{
    floatb::expr now;
    now.info.length = a.validlength();
    now.info.lowexp =a.NUM.num.back()?a.getlog() * n / logBase - now.info.length:a.EXP*n;
    now.leaf = &a;
    now.op = floatb::expr::optype::POW;
    now.extra = n;
    return now;
}

floatb::expr froot(const floatb& a, int n)
{
    floatb::expr now;
    now.info.length = a.validlength();
    now.info.lowexp =a.NUM.num.back()? a.getlog() / (n * logBase) - now.info.length:a.EXP/n;
    now.leaf = &a;
    now.op = floatb::expr::optype::ROOT;
    now.extra = n;
    return now;
}
#endif
#if fudian>1
floatb mathb::mathbpi;
floatb mathb::mathbln2;
bool mathb::strict=0;
floatb mathb::chudnovsky(int n,int need,bool pos)
{
	integer c=640320,k=power(c,6)/(9<<3),k1=power(c,3)/120,a=545140134,b=13591409;
	std::vector<bst>l;
	double f=(log(10)*14.15)/logBase;
	for(ll j=0;j<n;j++)
	{
		bst now;
		if(pos)
		{
			now.need=std::max((int)(need-(2*j)*f),1);
			now.p=j?integer((12*j-11)*(4*j-3))*integer((12*j-7)*(12*j-5))*integer((4*j-1)*(12*j-1)):1;
			now.q=j?power((2*j-1)*j,3)*k:1;
			now.t=(a*(2*j)+b)*now.p->NUM;
		}
		else
		{
			now.need=std::max((int)(need-(2*j+1)*f),1);
			now.p=j?integer((12*j-5)*(4*j-1))*integer((12*j-1)*(12*j+1))*integer((4*j+1)*(12*j+5)):1;
			now.q=j?power(j*(2*j+1),3)*k:k1;
			now.t=(a*(2*j+1)+b)*now.p->NUM;
		}
		now.p->setvalidlength(need);
		now.q.setvalidlength(need);
		now.t.setvalidlength(need);
		l.push_back(now);
	}
	samesign_sum(l,need);
	return l.back().t.divide(l.back().q);
}
void mathb::samesign_sum(std::vector<bst>&l,int need)
{
	bool extra=!l[0].pextra.NUM.num.empty();
	std::deque<floatb> h;
	while(l.size()>1)
	{
		std::vector<bst>nextl;
		int i=0;
		if(l.size()&1)
		{
			l[0].pflag=0;
			nextl.push_back(std::move(l[0]));i=1;
		}
		h.push_back(floatb());
		for(;i+1<l.size();i+=2)
		{
			bst &left=l[i],&right=l[i+1];
			bst now;
			now.need=left.need;
			bool needp=(i+2!=l.size());
			if(needp)
			{
				now.pflag=left.pflag&&right.pflag;
				if(now.pflag==0||h.back().NUM.num.empty())
				{
					now.p=right.p->multiply(*left.p,now.need);now.p->setvalidlength(need);
					if(now.pflag){h.back()=*now.p;}
				}
				else{now.p=bst::ptr_t::borrow(h.back());}
				if(extra){now.pextra=left.pextra.multiply(right.pextra,now.need);}
			}
			else{now.p=bst::ptr_t(new floatb(),true);}
			now.q=left.q.multiply(right.q,now.need);now.q.setvalidlength(need);
			now.t=floatb::addorsub(left.t.multiply(right.q,now.need),right.t.multiply(extra?left.p->multiply(left.pextra,now.need):*left.p,now.need),1);now.t.setvalidlength(need);
			nextl.push_back(std::move(now));
			bst l,r;
			std::swap(l,left);
			std::swap(r,right);
		}
		l=std::move(nextl);
	}
}
floatb mathb::getpi(int n0)
{
	int gap=mathbpi.validlength()-n0;
	if(gap<0)
	{
		int n=std::max(n0+50,100);
		int term=n*logBase/(log(10)*14.15)+2;
		int need=n+3;
		floatb y(640320,need),z(12,need);
		mathbpi=y*froot(y,2)/((chudnovsky(term/2,need,1)-chudnovsky(term/2,need,0))*z);
		mathbpi.setvalidlength(n);
		gap=mathbpi.validlength()-n0;
	}
	floatb ans;
	ans.NUM=mathbpi.leftshiftview(ans.ZERO,gap);
	ans.EXP=mathbpi.EXP+gap;
	ans.foldzero();
	return ans;
}
int mathb::samelimb(const floatb&a,const floatb&b)
{
	int avl=a.validlength(),bvl=b.validlength(),ahexp=a.EXP+avl,bhexp=b.EXP+bvl; ll aback=a.NUM.num.back(),bback=b.NUM.num.back();
	bool fail=ahexp!=bhexp||abs(aback-bback)>2;
	bool edge=0;
	if(ahexp==bhexp+1)
	{
		avl--;
		edge|=aback==1&&bback==Bmask;
	}
	else if(ahexp+1==bhexp)
	{
		bvl--;
		edge|=aback==Bmask&&bback==1;
	}
	if(fail&&!edge){return 0;}
	floatb c=floatb::addorsub(b,a,0);
	int cnt=-c.validlength()+(!c.NUM.num.back());
	if(a.EXP<b.EXP)
	{
		cnt+=bvl;
	}
	else
	{
		cnt+=avl;
	}
    return std::max(cnt,0);
}
floatb mathb::agm(floatb a,floatb b,int l)
{
     int la=a.validlength(),lb=b.validlength();
    if(l>la){l=la;}
    if(l>lb){l=lb;}
    if(l<1){l=1;}
    int good=samelimb(a,b),need=l+1;
    floatb  two(2,need);
    while(a.NUM.num.back()&&good<need-1)
    {
        if(good*10>need)
        {
            int n=need/(2*good);
            if(!n)
            {
                a=floatb::addorsub(a,b,1).divide(two);break;
            }
            floatb z=floatb::addorsub(a,b,0).divide(floatb::addorsub(a,b,1)),h(16384,need+1),z2=z.multiply(z),z4;
            h=floatb::addorsub(h,floatb(4096,need+1).multiply(z2),0);
            if(n>1){z4=z2.multiply(z2);h=floatb::addorsub(h,floatb(1280,need+1).multiply(z4),0);}
            if(n>2){h=floatb::addorsub(h,floatb(704,need+1).multiply(z4.multiply(z2)),0);}
            if(n>3){h=floatb::addorsub(h,floatb(469,need+1).multiply(z4.multiply(z4)),0);}
            floatb tmp;tmp.NUM=h.NUM;
            tmp.NUM.mul2pow(Blen-15);tmp.EXP=h.EXP-1;tmp.ZERO=h.ZERO;
            a=floatb::addorsub(a,b,1).multiply(tmp);break;
        }
        a.setvalidlength(need);
        b.setvalidlength(need);
        floatb c=floatb::addorsub(a,b,1).divide(two);
        b=a.multiply(b,need).calroot(2,need);
        a=std::move(c);
        good=samelimb(a,b);
    }
    a.setvalidlength(l);
    return a;
}
floatb mathb::atanh_1divm_mulm(int m,int n,int need,bool odd)//atanh(1/m)*m
{
    std::vector<bst>l;
    integer m4=power(m*m,2);
	double f=2*log(m)/logBase;
    for(ll j=0;j<n;j++)
    {
        bst now;
		if(odd)
		{
			now.p=bst::ptr_t(new floatb(),true);now.p->NUM=j?4*j-1:1;
			now.q.NUM=j?m4*(4*j+3):(m*m*3);
			now.need=std::max((int)(need-(2*j+1)*f),1);
		}
        else
		{
			now.p=bst::ptr_t(new floatb(),true);now.p->NUM=j?4*j-3:1;
			now.q.NUM=j?m4*(4*j+1):integer(1);
			now.need=std::max((int)(need-(2*j)*f),1);
		}
		now.p->setvalidlength(need);
        now.t=*now.p;
        now.q.setvalidlength(need);
        l.push_back(now);
    }
    samesign_sum(l,need);
	return l.back().t.divide(l.back().q);
}
floatb mathb::getln2(int n0)
{
	int gap=mathbln2.validlength()-n0;
	if(gap<0)
	{
		int n=std::max(n0+50,100);
		int a=26,b=4801,c=8749;
		int term=logBase*n/(4*log(a))+2,need=n+3;
		floatb aa=(atanh_1divm_mulm(a,term,need,0)+atanh_1divm_mulm(a,term,need,1))/floatb(a,need);
		term=logBase*n/(4*log(b))+2;
		floatb bb=(atanh_1divm_mulm(b,term,need,0)+atanh_1divm_mulm(b,term,need,1))/floatb(b,need);
		term=logBase*n/(4*log(c))+2;
		floatb cc=(atanh_1divm_mulm(c,term,need,0)+atanh_1divm_mulm(c,term,need,1))/floatb(c,need);
		mathbln2=floatb(18,need)*aa-floatb(2,need)*bb+floatb(8,need)*cc;
		mathbln2.setvalidlength(n);
		gap=mathbln2.validlength()-n0;
	}
	floatb ans;
	ans.NUM=mathbln2.leftshiftview(ans.ZERO,gap);
	ans.EXP=mathbln2.EXP+gap;
	ans.foldzero();
	return ans;
}
int mathb::mod_pidiv2(floatb a,floatb&r)
{
	if(a.EXP>=0){std::fputs("mod_pidiv2", stdout);exit(0);}
	floatb flag=integer((ll)(fftpi/4*Base));flag.EXP=-1;
	if(!a.absbigger(flag,1))
	{
		r=a;
		return 0;
	}
	int avl=a.validlength(),aexp=a.EXP,need=avl+2;
	int gap=need+aexp;
	bool fake=avl+aexp>0&&gap>0;
	if(fake){a.setvalidlength(avl+gap);}
	//参与运算的除数长度超过商长度才能商确定性
	//a=b*q+r,b*q要a.exp精确,q是a.exp+avl量级,b需精确到-avl参与运算
	//此时b长度avl超过商长度a.exp+avl
	floatb pidiv2=getpi(need);
	pidiv2.NUM.mul2pow(Blen-1);pidiv2.EXP--;
	int q=a.intdiv(pidiv2,r).num[0];
	q*=a.NUM.sign;
	if(r.absbigger(flag,1))
	{
		if(r.NUM.sign>0){r=floatb::addorsub(r,pidiv2,0);q++;}
		else{r=floatb::addorsub(r,pidiv2,1);q--;}
	}
	if(fake){r.clear(aexp);}
	return (q%4+4)&3;//a=q*(pi/2)+r mod 2pi
}
/*

#include"integerb.h"
#include<iostream>
int main()
{
    int test=100,k=20;
    floatb::fblen=test+k;
    floatb a=fln(fb(1)+fb(9.4e-234));
    floatb::fblen=test;
    floatb b=fln(fb(1)+fb(9.4e-234));
    std::cout<<mathb::samelimb(a,b)<<" "<<b.validlength()<<"\n";
    std::cout<<b.NUM.num[b.LOW]<<" "<<a.NUM.num[a.LOW+k]<<"\n";
    b.print(1,0);
}
*/
floatb mathb::ln_useagm(const floatb&a)
{
	if(a.NUM.num.back()==0||a.NUM.sign<0){std::fputs("ln", stdout);exit(0);}
	int l=a.validlength();
	floatb q=getpi(l+2).divide(floatb(2,l+2),l+2);
	ll h=(l+a.EXP-1)*Blen,k=l*Blen,m=k/2-h;
	while((h+m)*2<k){m++;}
	int q1=m/Blen,r1=m%Blen;
	if(r1<0){r1+=Blen,q1--;}
	floatb b;
	b.NUM=a.getview();
	b.NUM.mul2pow(r1);
	b.ZERO=a.ZERO+1;
	b.EXP=a.EXP+q1-1;
	int need=l+1;
	floatb ans=q.divide(agm(floatb(1,need),floatb(4,need).divide(b,need),need));
	if(m){ans=floatb::addorsub(ans,floatb(m,l+2).multiply(getln2(l+2)),0);}
	floatb flag;flag.NUM.num.push_back(Base>>1);flag.EXP=-1;
	if(a.absbigger(integer(2),1)||(!a.absbigger(flag,1))){ans.setvalidlength(l-(strict&&l>1&&(ans.validlength()+ans.EXP<=0)));
	}
	else
	{
		ans.setvalidlength(floatb::addorsub(floatb(1,1<<30),a,0).validlength()+(!strict&&(l+a.EXP>0)));
	}
	return  ans;
}
floatb mathb::exp_bst(const floatb&x,int endexp,int need)
{
    std::vector<mathb::bst>l;
	floatb h=x.from(2),u(1,2),v=u;//因为没有归一化from1无法保证会不会变成1bit垃圾
    for(ll j=0;;j++)
    {
        mathb::bst now;
        if(j){now.p=bst::ptr_t::borrow(x);}else{now.p=bst::ptr_t(new floatb(1,need),true);}
		now.pflag=j;
        now.q=floatb(j?j:1,need);
        now.t=*now.p;
		if(j)
		{
			u=u.multiply(h,2);
			v=v.multiply(floatb(j,2),2);
		}
		now.need=u.EXP-v.EXP-endexp;
		if(j&&now.need<1){break;}
        l.push_back(now);
    }
    mathb::samesign_sum(l,need);
    return l.back().t.divide(l.back().q);
}
//千问和deepseek优化的<20个limb时候的快速栈上计算
// ================= fixed-point small sin/cos fast path =================
class mathb::SmallFixed
{
public:
    static constexpr int MAXE = 32;
    static int E;
    using fx = ll[MAXE + 2];

    static inline void zero(fx v) { std::memset(v, 0, sizeof(fx)); }
    static inline void copy(fx d, const fx s) { std::memcpy(d, s, sizeof(fx)); }
    static inline int top(const fx v) { int i = E + 1; while (i > 0 && !v[i]) i--; return i + 1; }
    static inline bool iszero(const fx v) { for (int i = 0; i <= E + 1; i++) if (v[i]) return false; return true; }

    static void mul(fx out, const fx a, int ta, const fx b, int tb, int keep)
    {
        int kmin = E + 2 - keep; if (kmin < 0) kmin = 0;
        for (int k = 0; k < kmin; k++) out[k] = 0;
        int tlo = kmin + E, thi = ta + tb - 2;
        if (thi < tlo - 1) { for (int k = kmin; k <= E + 1; k++) out[k] = 0; return; }
        u128 acc = 0;
        for (int t = tlo - 1; t <= thi; t++) {
            int i0 = t - (tb - 1); if (i0 < 0) i0 = 0;
            int i1 = t < ta - 1 ? t : ta - 1;
            for (int i = i0; i <= i1; i++) acc += (u128)a[i] * b[t - i];
            if (t >= tlo) out[t - E] = (ll)(acc & Bmask);
            acc >>= Blen;
        }
        int kz = thi + 1 - E; if (kz < kmin) kz = kmin;
        for (int k = kz; k <= E + 1; k++) out[k] = 0;
        for (int t = thi + 1; t <= 2 * E + 1 && acc; t++) { out[t - E] = (ll)(acc & Bmask); acc >>= Blen; }
    }

    static void sqr(fx out, const fx a, int ta, int keep)
    {
        int kmin = E + 2 - keep; if (kmin < 0) kmin = 0;
        for (int k = 0; k < kmin; k++) out[k] = 0;
        int tlo = kmin + E, thi = 2 * ta - 2;
        if (thi < tlo - 1) { for (int k = kmin; k <= E + 1; k++) out[k] = 0; return; }
        u128 acc = 0;
        for (int t = tlo - 1; t <= thi; t++) {
            int i0 = t - (ta - 1); if (i0 < 0) i0 = 0;
            int i1 = t < ta - 1 ? t : ta - 1;
            int ih = (t - 1) >> 1; if (ih > i1) ih = i1;
            for (int i = i0; i <= ih; i++) acc += ((u128)a[i] * a[t - i]) << 1;
            if (!(t & 1)) { int im = t >> 1; if (im >= i0 && im <= i1) acc += (u128)a[im] * a[im]; }
            if (t >= tlo) out[t - E] = (ll)(acc & Bmask);
            acc >>= Blen;
        }
        int kz = thi + 1 - E; if (kz < kmin) kz = kmin;
        for (int k = kz; k <= E + 1; k++) out[k] = 0;
        for (int t = thi + 1; t <= 2 * E + 1 && acc; t++) { out[t - E] = (ll)(acc & Bmask); acc >>= Blen; }
    }

    static inline void add(fx s, const fx t) {
        u128 k = 0;
        for (int i = 0; i <= E + 1; i++) { k += (u128)s[i] + t[i]; s[i] = (ll)(k & Bmask); k >>= Blen; }
    }
    static inline void sub(fx s, const fx t) {
        ll br = 0;
        for (int i = 0; i <= E + 1; i++) { ll d = s[i] - t[i] - br; br = d < 0; s[i] = d + (br << Blen); }
    }
    static inline void sub_one(fx s) {
        ll br = 1;
        for (int i = E; i <= E + 1 && br; i++) { ll d = s[i] - br; br = d < 0; s[i] = d + (br << Blen); }
    }
    static inline void shl1(fx v) {
        ull k = 0;
        for (int i = 0; i <= E + 1; i++) { ull c = ((ull)v[i] << 1) | k; v[i] = (ll)(c & Bmask); k = c >> Blen; }
    }
    static void shr(fx v, int m) {
        if (m < 1) return;
        int w = m / Blen, r = m % Blen;
        if (w > E + 1) { zero(v); return; }
        if (r) {
            for (int i = 0; i + w <= E + 1; i++) {
                ull lo = (ull)v[i + w] >> r;
                ull hi = (i + w + 1 <= E + 1) ? ((ull)v[i + w + 1] << (Blen - r)) : 0;
                v[i] = (ll)((lo | hi) & Bmask);
            }
        } else {
            for (int i = 0; i + w <= E + 1; i++) v[i] = v[i + w];
        }
        for (int i = E + 2 - w; i <= E + 1; i++) if (i >= 0) v[i] = 0;
    }
    static void divsmall(fx t, ll d) {
        if (d == 1) return;
        u128 den = (u128)(ull)d;
        u128 inv = (u128)(-1) / den;
        u128 rem = 0;
        for (int i = E + 1; i >= 0; i--) {
            u128 cur = (rem << Blen) + (ull)t[i];
            u128 nr;
            u128 q = ib_divrem_preinv(cur, den, inv, &nr);
            rem = nr;
            t[i] = (ll)q;
        }
    }
    static void from_floatb(fx v, const floatb& f) {
        zero(v);
        integer::view w = f.getview();
        for (int i = 0; i <= E + 1; i++) {
            ll idx = (ll)i - E - f.EXP - f.ZERO;
            if (idx >= 0 && idx < w.len) v[i] = w.ptr[idx];
        }
    }
    static floatb to_floatb(const fx v, int sign) {
        integer n; n.num.assign(v, v + E + 2); n.sign = sign;
        while (n.num.size() > 1 && !n.num.back()) n.num.pop_back();
        floatb f(n); f.EXP = -E; f.foldzero();
        return f;
    }
    static inline void one_minus_sq(fx u, const fx s, int ts) {
        sqr(u, s, ts, E + 2);
        ll br = 0;
        for (int i = 0; i <= E + 1; i++) {
            ll d = (i == E ? 1 : 0) - u[i] - br;
            br = d < 0;
            u[i] = d + (br << Blen);
        }
    }

    static bool exp(floatb a, int l, floatb& out)
    {
        if (!a.NUM.num.back()) { out = floatb(1, l); return true; }
        if (l < 1 || l > MAXE - 6) return false;
        int sg = a.NUM.sign;
        E = l + 2;
        if (E < 0 || E > MAXE - 2) return false;
        a.NUM.sign = 1;
        int m = (int)(a.getlog() / log(2)) + 25;
        if (m < 0) m = 0;
        fx A; from_floatb(A, a); shr(A, m);
        int ta = top(A);
        if (ta <= 1) { out = floatb(1, l); return true; }
        fx S, T;
        zero(T); T[E] = 1; copy(S, T); int tT = E + 1;
        for (ll j = 1;; j++) {
            if (tT + ta - 2 < E - 1) break;
            fx tmp; mul(tmp, T, tT, A, ta, E + 2); copy(T, tmp);
            if (iszero(T)) break;
            divsmall(T, j);
            if (iszero(T)) break;
            tT = top(T);
            add(S, T);
            if (tT <= 1) break;
        }
        int kexp = 0;
        int fs = m < 16 ? m : 16;
        for (int i = 0; i < fs; i++) {
            fx tmp; sqr(tmp, S, top(S), E + 2); copy(S, tmp);
            int sh = 0;
            while (top(S) > E + 1) { shr(S, Blen); sh++; }
            kexp = 2 * kexp + sh;
        }
        out = to_floatb(S, 1);
        out.EXP += kexp;
        out.setvalidlength(l + 2);
        for (int i = fs; i < m; i++) out = out.multiply(out, l + 2);
        if (sg < 0) out = floatb(1, l + 1).divide(out, l + 1);
        out.setvalidlength(l);
        return true;
    }

    static bool atan(floatb a, int l, floatb& out)
    {
        if (!a.NUM.num.back()) { out = floatb(0, l); return true; }
        if (l < 1 || l > MAXE - 6) return false;
        E = l + 2 - (a.EXP + a.ZERO);
        if (E < 0 || E > MAXE - 2) return false;
        a.NUM.sign = 1;
        fx A; from_floatb(A, a);
        int ta = top(A);
        if (ta <= 1) return false;
        fx A2; sqr(A2, A, ta, E + 2); int ta2 = top(A2);
        fx S, T; copy(S, A); copy(T, A); int tT = ta;
        for (ll j = 1;; j++) {
            fx tmp; mul(tmp, T, tT, A2, ta2, E + 2); copy(T, tmp);
            if (iszero(T)) break;
            fx U; copy(U, T);
            divsmall(U, 2 * j + 1);
            if (iszero(U)) break;
            tT = top(T);
            if (j & 1) sub(S, U); else add(S, U);
            if (tT <= 1) break;
        }
        out = to_floatb(S, 1);
        out.setvalidlength(l);
        return true;
    }

static bool sincos(floatb a, bool returns0, bool change, int ssign, int csign, int l, floatb& out)
    {
        if (!a.NUM.num.back()) return false;
        if (-l > MAXE - 4) return false;
        E = -l + 3;
        if (E < 0 || E > MAXE - 2) return false;
        a.NUM.sign = 1;
        int m = (int)((a.getlog() + logBase * 0.2) / log(2)); if (m < 0) m = 0;
        fx A; from_floatb(A, a); shr(A, m);
        int ta = top(A);
        fx B2; sqr(B2, A, ta, E + 2); int tb2 = top(B2);
        fx S, T; int tT;
        if (returns0) { copy(T, A); copy(S, A); tT = ta; }
        else { zero(T); T[E] = 1; copy(S, T); tT = E + 1; }
        for (ll j = 1;; j++) {
            if (tT + tb2 - 2 < E - 1) break;
            fx tmp; mul(tmp, T, tT, B2, tb2, E + 2); copy(T, tmp);
            if (iszero(T)) break;
            divsmall(T, returns0 ? (2 * j) * (2 * j + 1) : (2 * j - 1) * (2 * j));
            if (iszero(T)) break;
            tT = top(T);
            if (j & 1) sub(S, T); else add(S, T);
            if (tT <= 2) break;
        }
        int tS = top(S);
        if (returns0) {
            if (m == 0) {
                out = to_floatb(S, change ? csign : ssign);
                out.clear(l);
                return true;
            }
            fx U; one_minus_sq(U, S, tS);
            floatb c1 = to_floatb(U, 1).calroot(2, E + 1);
            fx C; from_floatb(C, c1); int tC = top(C);
            for (int i = 0; i < m; i++) { fx tmp; sqr(tmp, C, tC, E + 2); copy(C, tmp); shl1(C); sub_one(C); tC = top(C); }
            one_minus_sq(U, C, tC);
            out = to_floatb(U, 1).calroot(2, E - 1);
            out.clear(l);
            out.NUM.sign = change ? csign : ssign;
        } else {
            fx C; copy(C, S); int tC = tS;
            for (int i = 0; i < m; i++) { fx tmp; sqr(tmp, C, tC, E + 2); copy(C, tmp); shl1(C); sub_one(C); tC = top(C); }
            out = to_floatb(C, change ? ssign : csign);
            out.clear(l);
        }
        return true;
    }
};
int mathb::SmallFixed::E = 0;
floatb mathb::exp_usebs(const floatb&a)
{
	if(a.getlog()>20||a.EXP>-1){std::fputs("exp", stdout);exit(0);}
    int l=-a.EXP;
	if(!strict)
	{
		l+=(a.EXP+a.validlength()>0);
	}
	if(!a.absbigger(integer(1),1)){l=std::min(floatb::fblen,l);}
	if(l<=26){ floatb small; if(SmallFixed::exp(a,l,small)) return small; }
	floatb b;
    int m=std::max((int)(a.getlog()/log(2)+30),0);
    if(m)
    {
        int q=m/Blen,r=m%Blen;
        if(r){q++,r-=Blen;}
        b.NUM=a.getview();
        b.NUM.mul2pow(-r);
        b.EXP=a.EXP-q;
        b.ZERO=a.ZERO;
    }
    else{b=a;}
	b.NUM.sign=1;
    integer::view  bview=b.getview();
    int lb=bview.len,bexp=b.ZERO+b.EXP;
    int need=l+2;
    floatb ans(1,need);
    int gap=2,nextlb;
    do
    {
        floatb h;
        nextlb=std::max(lb-1-gap,0);
        h.NUM=integer::view(bview.ptr,nextlb,lb-1,bview.sign);
        if(h.NUM.num.back())
        {
            h.EXP=bexp+nextlb;
			if(h.validlength()+h.EXP<-need-1){break;}
            h.setvalidlength(need);
			ans=ans.multiply(exp_bst(h,-need-1,need),need);
        }
        gap<<=1;
    }while(lb=nextlb);
    for(int i=0;i<m;i++){ans=ans.multiply(ans,need);}
	if(a.NUM.sign<0){ans=floatb(1,l+1).divide(ans,l+1);}
	ans.setvalidlength(l);
    return ans;
}
floatb mathb::atan_m_divm(const floatb&m4,const floatb&m2,int n,int need,bool odd)//atan(m)/m
{
    std::vector<mathb::bst>l;
	double f=-m2.getlog()/logBase;
    for(ll j=0;j<n;j++)
    {
        mathb::bst now;
		now.pflag=j;
		if(odd)
		{
            //now.p=j?m4.multiply(floatb(4*j-1,need),need):m2;
			now.p=j?bst::ptr_t::borrow(m4):bst::ptr_t::borrow(m2);
			now.pextra=floatb(j?4*j-1:1,need);
            now.q.NUM=j?4*j+3:3;
			now.need=std::max((int)(need-(2*j+1)*f),1);
		}
        else
		{
            //now.p=j?m4.multiply(floatb(4*j-3,need),need):floatb(1,need);
			now.p=j?bst::ptr_t::borrow(m4):bst::ptr_t(new floatb(1,need),true);
			now.pextra=floatb(j?4*j-3:1,need);
            now.q.NUM=j?4*j+1:1;
			now.need=std::max((int)(need-(2*j)*f),1);
		}
        now.t=now.p->multiply(now.pextra,need);
        now.q.setvalidlength(need);
        l.push_back(now);
    }
    mathb::samesign_sum(l,need);
	return l.back().t.divide(l.back().q);
}
floatb mathb::atan_usebs(const floatb&x)
{
    bool flag=x.absbigger(integer(1),0);
    floatb a;
	int l=x.validlength();
    if(flag)
	{
		l=std::min(floatb::fblen,x.EXP+2*l+1);//1/x,x是u=x.vl+x.exp量级,1/x最高是-u,最低是-u-x.vl
		a=floatb(1,l).divide(x,l);
	}
    else{a=x;}
    a.NUM.sign=1;
    int m=0;
	a.setvalidlength(++l);
    if(floatb::fblen<=9 && a.getlog()<log(0.05))
    {
        floatb sum;
        if(SmallFixed::atan(a,l,sum))
        {
            floatb ans=std::move(sum);
            if(flag)
            {
                ans=floatb::addorsub(mathb::getpi(l).divide(floatb(2,l)),ans,0);
                if(l>1&&ans.EXP+ans.validlength()<1){l--;}
            }
            if(x.NUM.sign<0){ans.NUM.sign=-1;}
            ans.setvalidlength(--l);
            return ans;
        }
    }
    while(a.getlog()>-logBase*(l>15?0.25:0.2))
    {
        m++;
		floatb one(1,l+3);
        floatb b=floatb::addorsub(a.multiply(a),one,1);
        a=a.divide(floatb::addorsub(b.calroot(2,l),one,1));
    }
    floatb sum;
    bool smallok=false;
    if(floatb::fblen<=9) smallok=SmallFixed::atan(a,l,sum);
    if(!smallok)
    {
        int endexp=a.EXP-1;
        int gap=endexp>-50?100:2,highexp;
        sum=floatb(0,3-endexp);
        while(a.NUM.num.back()&&(highexp=a.EXP+a.validlength())>endexp)
        {
            integer::view aview=a.getview();
            floatb b;
            int bstart=std::max(aview.len-gap,0);
            b.NUM=integer::view(aview.ptr,bstart,aview.len-1,aview.sign);
            b.EXP=a.EXP+a.ZERO+bstart;
            int need=highexp-endexp+1;
            b.setvalidlength(need);
            int term=logBase*need/(-b.getlog()*4)+1;
            floatb m2=b.multiply(b),m4=m2.multiply(m2);
            sum=floatb::addorsub(sum,floatb::addorsub(atan_m_divm(m4,m2,term,need,0),atan_m_divm(m4,m2,term,need,1),0).multiply(b),1);
            if(!bstart){break;}
            a=floatb::addorsub(a,b,0).divide(floatb::addorsub(floatb(1,3-endexp),a.multiply(b),1));
            gap<<=1;
        }
    }
    floatb ans;
    if(m)
    {
        int q=m/Blen,r=m%Blen;
        ans.NUM=sum.getview();
        ans.NUM.mul2pow(r);
        ans.EXP=sum.ZERO+sum.EXP+q;
        ans.setvalidlength(l);
    }
    else{ans=sum;}
    if(flag){ans=floatb::addorsub(mathb::getpi(l).divide(floatb(2,l)),ans,0);if(strict&&l>1&&ans.EXP+ans.validlength()<1){l--;}}
    if(x.NUM.sign<0){ans.NUM.sign=-1;}
    ans.setvalidlength(--l);
    return ans;
}
floatb mathb::sinx_divx(const floatb&x4,const floatb&x2,int endexp,int need,bool odd)
{
    std::vector<mathb::bst>l;
    floatb h=x4.from(2),u,v;
    for(ll j=0;;j++)
    {
        mathb::bst now;
		now.pflag=j;
        if(odd)
        {
            now.p=j?bst::ptr_t::borrow(x4):bst::ptr_t::borrow(x2);
			now.q.NUM=j?integer((i128)(4*j+3)*(4*j+2)*(4*j+1)*(4*j)):integer(6);
        }
        else
        {
            now.p=j?bst::ptr_t::borrow(x4):bst::ptr_t(new floatb(1,need),true);
			now.q.NUM=j?integer((i128)(4*j+1)*(4*j)*(4*j-1)*(4*j-2)):integer(1);
        }
        if(j)
        {
            u=u.multiply(h,2);
            v=v.multiply(now.q.from(2),2);
        }
        else
        {
            u=now.p->from(2);
            v=now.q.from(2);
        }
        now.need=u.EXP-v.EXP-endexp;
        if(now.need<1){break;}
        now.p->setvalidlength(need);
        now.q.setvalidlength(need);
        now.t=*now.p;
        l.push_back(now);
    }
    if(l.empty()){return floatb(0,(1<<30));}
    mathb::samesign_sum(l,need);
    return l.back().t.divide(l.back().q);
}
floatb mathb::sincos_usebs(const floatb&x,bool returnsin,int l,floatb*another)//l>0则为结果接近1时maxlen语义,l<0尝试误差Base^l(l被钳制到a.exp)
//a先规约到+-pi/4,再/2到很小,a误差a.exp级别
//sin,cos误差a.exp级别,cosa当a->0精度扩展,但是保守到a.exp级别
//s0<-c0s1+s0c1,c0<-c0c1-s0s1
//s1,c1的最低有效级别为endexp,这样更新误差传递合法(因s,c<1)
//s1量级u=b.exp+b.validlength,sneed=u-endexp;
{
    floatb a;
    int  h=mathb::mod_pidiv2(x.from(x.validlength()+(!strict&&x.EXP+x.validlength()>0)),a);
	int  g;//x的象限0,1,2,3
	if(a.NUM.sign<0){g=(h+3)&3;}
	else{g=h;}
	int ssign=g<2?1:-1;//sinx的符号
	int csign=(g==0||g==3)?1:-1;
	bool change=h&1;
	bool returns0=(returnsin!=change);//返回sina
	if(l>0)
	{
		if(another){std::fputs("sincos", stdout);exit(0);}
		if(returns0){l=a.EXP;}
		else{l=-l;}//此时限制长度,因归一化到pi/4所以此时接近1
	}
	if(l<a.EXP){l=a.EXP;}
	else{a.clear(l-1);}
	if((a.validlength()+a.EXP)*2<l-10)
	{
		floatb s0=std::move(a),c0=floatb(1,-a.EXP);
		if(change){std::swap(s0,c0);}
		s0.clear(l),c0.clear(l);
		s0.NUM.sign=ssign,c0.NUM.sign=csign;
		if(returnsin){if(another){*another=std::move(c0);}return s0;}
		else{if(another){*another=std::move(s0);}return c0;}
	}
    	a.NUM.sign=1;
	if(!another){ floatb small; if(SmallFixed::sincos(a,returns0,change,ssign,csign,l,small)) return small; }
int m=(a.getlog()+logBase*(-a.EXP>15?0.25:0.2))/log(2);
    if(m>0)
    {
        int q=m/Blen,r=m%Blen;
        if(r){r-=Blen;q++;}
        a.NUM.mul2pow(-r);
        a.EXP-=q;
    }
    a.NUM.sign=1;
    int endexp=l-2;
    integer::view aview=a.getview();
    floatb s0(0,3-endexp),c0(1,3-endexp);
    int gap=l>-50?100:2,lb=aview.len,nextlb,bexp=a.EXP+a.ZERO;
	bool both=another&&m<=0;
    do
    {
        floatb b;
        nextlb=std::max(lb-1-gap,0);
        b.NUM=integer::view(aview.ptr,nextlb,lb-1,aview.sign);
        if(b.NUM.num.back())
        {
            b.EXP=bexp+nextlb;
            int sneed=b.EXP+b.validlength()-endexp+1;
			if(sneed<1){break;}
			b.setvalidlength(sneed);
            floatb b2=b.multiply(b),b4=b2.multiply(b2);
            floatb s1=floatb::addorsub(sinx_divx(b4,b2,endexp,sneed,0),sinx_divx(b4,b2,endexp,sneed,1),0).multiply(b);
            floatb c1;
			if((s1.EXP+s1.validlength())*2<endexp-5){c1=floatb(1,3-endexp);}
			else
			{
                c1=floatb::addorsub(floatb(1,1<<30),s1.multiply(s1),0).calroot(2,3-endexp);
			}
            if(nextlb||both)
            {
                floatb o=floatb::addorsub(c0,s0,1).multiply(floatb::addorsub(c1,s1,1)),p=c0.multiply(c1),q=s0.multiply(s1);
                c0=floatb::addorsub(p,q,0);s0=floatb::addorsub(floatb::addorsub(o,p,0),q,0);
            }
            else if(returns0&&m<=0){s0=floatb::addorsub(s0.multiply(c1),c0.multiply(s1),1);}
            else{c0=floatb::addorsub(c0.multiply(c1),s0.multiply(s1),0);}
        }
        gap<<=1;
    }while(lb=nextlb);
	//s0=sina,c0=cosa
	if(both)
	{
		if(change){std::swap(s0,c0);}//s0=sinx,c0=cosx
		s0.clear(l),c0.clear(l);
		s0.NUM.sign=ssign,c0.NUM.sign=csign;
		if(returnsin){*another=std::move(c0);return s0;}
		else{*another=std::move(s0);return c0;}
	}
	if(returns0&&m<=0)
	{
		s0.clear(l);
		s0.NUM.sign=change?csign:ssign;
		return s0;
	}
    for(int i=0;i<m;i++)
    {
        floatb b=c0.multiply(c0);
        b.NUM.mul2pow(1);
        c0=floatb::addorsub(b,floatb(1,1<<30),0);
    }
	if(returns0||another)
	{
		if((c0.EXP+c0.validlength())*2<endexp-5){s0=floatb(1,3-endexp);}
		else
		{
			floatb h=floatb(1,1<<30)-c0*c0;
			s0=h.calroot(2,(h.validlength()+h.EXP)/2-endexp);
		}
	}
	s0.clear(l),c0.clear(l);
	s0.NUM.sign=change?csign:ssign;
	c0.NUM.sign=change?ssign:csign;
	if(returns0)
	{
		if(another){*another=std::move(c0);}
		return s0;
	}
	if(another){*another=std::move(s0);}
	return c0;
}
floatb fln(const floatb&a){return mathb::ln_useagm(a);}
floatb fexp(const floatb&a){return mathb::exp_usebs(a);}
floatb fatan(const floatb&a){return mathb::atan_usebs(a);}

floatb fsin(const floatb&a){return mathb::sincos_usebs(a,1,floatb::fblen);}
floatb fcos(const floatb&a){return mathb::sincos_usebs(a,0,floatb::fblen);}
floatb ftan(const floatb&a){ floatb c,s=mathb::sincos_usebs(a,1,-(1<<30),&c); return s.divide(c); }

#endif
