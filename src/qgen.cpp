// qgen.cpp v8.1 — поиск квадратичных многочленов f(n)=a n^2+b n+c, дающих на L и более
// последовательных целых n попарно различные ПОЛОЖИТЕЛЬНЫЕ простые значения.
// Семейство Эйлера (D = -163 t^2) исключено (в anchor — помечается).
//
// Сборка:  g++ -O3 -march=native -std=c++17 -pthread qgen.cpp -o qgen
// Справка: qgen help
//
// Режимы:
//   search   — блоки длины >= L, все значения в (T, X]                       [строго, полно]
//   anchor   — блоки длины >= L со значениями <= X, содержащие значение <= T  [строго, полно]
//   all      — search + anchor = ВСЕ блоки длины >= L со значениями <= X     [строго, полно]
//   top      — как search, но только лучшие P% дискриминантов по прогнозу     [эвристика, неполно]
//   check    — проверить конкретный многочлен a b c
//   info     — локальная структура дискриминанта D
//   selftest — встроенные регрессионные тесты
// Старый вызов  qgen L X threads [T] [both|neg|pos] [Dlo Dhi]  по-прежнему работает (= search).
//
// Строгие локальные условия (для блоков со значениями > T >= 2L+1):
//  (1) нечётное p <= L: у f нет корней mod p  => (D/p) != +1, а при p|D обязательно p|a, p|b;
//  (2) нечётное p в (L,T]: максимальный циклический промежуток без корней mod p >= L
//      (для двух корней max(d,p-d)-1 >= L, d = sqrt(D)/a mod p — не зависит от b, c);
//  (3) значения нечётны: D = 5 mod 8 при нечётном a, 4|D при чётном a;
//  (4) значения в (T,X] => дискретные границы для |a| и D (лемма 4 статьи; см. initTables и processD).
//      [v8: the old continuous bounds quoted here in v6/v7 were wrong for D > 0; the code has used the
//       discrete bounds since v4.]
//
// v8 (December 2026): 2.9-3.1x faster on real L = 41 portions; output identical to v7 (tests/compare_v7_v8.sh).
//   - roots(): explicit square roots modulo 2^k and modulo powers of ramified primes (v7 tried every x < m);
//     square roots modulo primes > 2^16 by one Montgomery exponentiation; per-thread memo of sqrt(N) mod q;
//     packed component records; candidates processed in batches of 16 with prefetching of their records.
//   - intervals(): interval ends found from the real roots (v7 walked from the middle one step at a time);
//     no libm floorl/ceill calls.
//   - form(): D mod p and sqrt(D) mod p cached per D; residues of a, b, c through double reciprocals.
//   - search loop: blocks of discriminants below --dlo are no longer visited.
#if defined(__MINGW32__) && defined(__AVX2__)
#pragma GCC target("prefer-vector-width=128")   // Windows x64: стек выровнен на 16 байт (исправление Devin)
#endif
#if defined(__MINGW32__) && !defined(__USE_MINGW_ANSI_STDIO)
#define __USE_MINGW_ANSI_STDIO 1   // printf со стандартными %lld/%llu под MinGW (msvcrt)
#endif
#include <bits/stdc++.h>
#ifdef _WIN32
#include <windows.h>
#endif
using namespace std;
typedef long long I; typedef unsigned long long U; typedef __int128 W;

// ============================ параметры и таблицы ============================
static int L; static I X, T; static int Psieve; static int IVMAX; static I Umax; static int SQMAX;
static vector<int> primes, spf, pidx;
static vector<uint32_t> sqoff; static vector<uint16_t> sqv;   // sqrt mod p, p<=SQMAX
static vector<uint32_t> ivoff; static vector<uint16_t> ivv;   // 1/x mod p,  p<=Psieve
static vector<uint32_t> smallmask; static vector<int> smallp; // простые <= L (smallp[0]=2)
static vector<int> gapp;                                     // нечётные простые в (L,T]
static vector<int> scP; static vector<double> scIn, scRam, scSp; // веса прогноза
static vector<vector<float>> lsv; static vector<double> scBest; // прогноз для пары (D,a)
static bool QUIET=false; static thread_local bool CTRL=false; static double CTRLP=0;
// v3: L-гладкие отсевы и разложения u
static vector<I> rough;                  // нечётные u<=Umax без простых делителей <= L (включая 1)
static vector<uint32_t> cOff;          // компоненты u = prod m_i, идемпотенты E_i
// v8: one packed record per component (v7 kept m, q, f, E in four separate 8-byte arrays: four cache misses per component)
struct Comp{ uint32_t m, q, E, pf; };    // pf = (f << 27) | index of the prime q in primes[]
static vector<Comp> comps; static size_t NPU=0;   // NPU: number of primes <= Umax
static size_t NPS=0, PIL=0; static vector<double> pinvS;   // v8: primes <= Psieve and their reciprocals; v8.1: PIL = index of the first prime > L

static inline int md(I x, int p){ int r=(int)(x%p); return r<0?r+p:r; }
// v8: x mod p through a double reciprocal (exact for |x| < 2^52, p < 2^26: the quotient is off by at most one)
static inline int mdF(I x, int p, double pinv){ if(x>-(1LL<<52) && x<(1LL<<52)){ I q=(I)((double)x*pinv); I r=x-q*p; while(r<0) r+=p; while(r>=p) r-=p; return (int)r; } return md(x,p); }
static inline int md32(int x, int p){ int r=x%p; return r<0?r+p:r; }
// v8: exact floor / ceil / round of a long double without the (slow, x87) libm calls
static inline I flI(long double x){ if(!(fabsl(x)<4.0e18L)) return (I)floorl(x); I t=(I)x; return ((long double)t>x)? t-1 : t; }
static inline I clI(long double x){ if(!(fabsl(x)<4.0e18L)) return (I)ceill(x); I t=(I)x; return ((long double)t<x)? t+1 : t; }
static inline I rdI(long double x){ return x>=0 ? flI(x+0.5L) : -flI(-x+0.5L); }
// v8: products of residues below 2^32 fit in 64 bits; __int128 division (a libgcc call) only for larger moduli
static inline U mulm(U a,U b,U m){ return m<=0xFFFFFFFFULL ? a*b%m : (U)((W)a*b%m); }
static U powm(U a,U e,U m){ U r=1%m; a%=m; while(e){ if(e&1) r=mulm(r,a,m); a=mulm(a,a,m); e>>=1;} return r; }
// v8: Jacobi symbol (a/n), n odd positive; equals the Legendre symbol for prime n. No multiplications.
static inline int jacobi(U a,U n){ a%=n; int t=1;
  while(a){ int z=__builtin_ctzll(a); a>>=z; if((z&1) && ((n&7)==3||(n&7)==5)) t=-t;
    if((a&3)==3 && (n&3)==3) t=-t; U r=n%a; n=a; a=r; }
  return n==1?t:0; }
static bool isprime64(U n){ if(n<2) return false; for(U p:{2,3,5,7,11,13,17,19,23,29,31,37}) if(n%p==0) return n==p;
  U d=n-1; int s=__builtin_ctzll(d); d>>=s;
  for(U a:{2ULL,325ULL,9375ULL,28178ULL,450775ULL,9780504ULL,1795265022ULL}){ U x=powm(a%n,d,n); if(!x||x==1||x==n-1) continue;
    bool ok=false; for(int i=1;i<s;i++){ x=mulm(x,x,n); if(x==n-1){ok=true;break;} } if(!ok) return false; } return true; }
static int tonelli(U r,U p){
  if(p%4==3) return (int)powm(r,(p+1)/4,p);
  U q=p-1; int s=0; while(!(q&1)){q>>=1;s++;} U z=2; while(jacobi(z,p)!=-1) z++;
  U m=s,c=powm(z,q,p),t=powm(r,q,p),R=powm(r,(q+1)/2,p);
  while(t!=1){ U i=0,tt=t; while(tt!=1){tt=mulm(tt,tt,p);i++;} U b=c; for(U j=0;j+1<m-i;j++) b=mulm(b,b,p); m=i; c=mulm(b,b,p); t=mulm(t,c,p); R=mulm(R,b,p); }
  return (int)R; }

// v8: fast square roots modulo primes 2^16 < p < 2^26 (the large prime factors of u in roots()).
// Products of residues are below 2^52, hence exact in double; the quotient from a double reciprocal
// is off by at most one, which the two corrections fix. No hardware division in the inner loop.
static inline U mulD(U a,U b,U p,double pinv){ U ab=a*b; U q=(U)((double)ab*pinv); I r=(I)(ab-q*p); if(r<0) r+=(I)p; else if(r>=(I)p) r-=(I)p; return (U)r; }
static inline U powD(U a,U e,U p,double pinv){ U r=1; while(e){ if(e&1) r=mulD(r,a,p,pinv); a=mulD(a,a,p,pinv); e>>=1; } return r; }
// v8: 32-bit Montgomery arithmetic for odd p < 2^31: one modular product = three integer
// multiplications, ~12 cycles of latency (the double-reciprocal product above has ~20).
struct Mont{ uint32_t p, ni, one;
  explicit Mont(uint32_t p_):p(p_){ uint32_t x=p; for(int i=0;i<4;i++) x*=2-p*x; ni=0u-x; one=(uint32_t)((1ULL<<32)%p); }
  inline uint32_t redc(uint64_t t) const { uint32_t m=(uint32_t)t*ni; uint64_t u=(t+(uint64_t)m*p)>>32; return (uint32_t)(u>=p?u-p:u); }
  inline uint32_t mul(uint32_t a,uint32_t b) const { return redc((uint64_t)a*b); }
  inline uint32_t to(uint32_t a) const { return (uint32_t)(((uint64_t)a*one)%p); }
  inline uint32_t pw(uint32_t a,uint32_t e) const { uint32_t r=one; while(e){ if(e&1) r=mul(r,a); a=mul(a,a); e>>=1; } return r; } };
// a square root of r modulo the prime p, or -1 if r is a non-residue (0 < r < p)
static int sqrtBig(U r,U p){ double pinv=1.0/(double)p;
  if((p&3)==3){ Mont M((uint32_t)p); uint32_t rM=M.to((uint32_t)r), x=M.pw(rM,(uint32_t)((p-3)/4)), y=M.mul(rM,x);    // y=r^((p+1)/4), y*x=r^((p-1)/2)
    return M.mul(y,x)==M.one ? (int)M.redc(y) : -1; }
  if((p&7)==5){ Mont M((uint32_t)p); uint32_t rM=M.to((uint32_t)r), r2=rM+rM; if(r2>=p) r2-=(uint32_t)p;            // Atkin
    uint32_t v=M.pw(r2,(uint32_t)((p-5)/8)), i=M.mul(r2,M.mul(v,v)), im1=i>=M.one? i-M.one : i+(uint32_t)p-M.one;
    uint32_t y=M.mul(M.mul(rM,v),im1); return M.mul(y,y)==rM ? (int)M.redc(y) : -1; }
  if(jacobi(r,p)!=1) return -1;                                                                                  // p = 1 mod 8: Tonelli-Shanks
  U q=p-1; int s=0; while(!(q&1)){q>>=1;s++;} U z=2; while(jacobi(z,p)!=-1) z++;
  U m=s,c=powD(z,q,p,pinv),t=powD(r,q,p,pinv),R=powD(r,(q+1)/2,p,pinv);
  while(t!=1){ U i=0,tt=t; while(tt!=1){tt=mulD(tt,tt,p,pinv);i++;} U b=c; for(U j=0;j+1<m-i;j++) b=mulD(b,b,p,pinv); m=i; c=mulD(b,b,p,pinv); t=mulD(t,c,p,pinv); R=mulD(R,b,p,pinv); }
  return (int)R; }
// sqrt(D) mod p: 0 если p|D, -1 если невычет
static inline int sqrtp(I D,int p){ int r=md(D,p); if(!r) return 0;
  if(p<=SQMAX){ uint16_t v=sqv[sqoff[pidx[p]]+r]; return v==65535?-1:v; }
  if(p<(1<<26)) return sqrtBig((U)r,(U)p); if(jacobi((U)r,(U)p)!=1) return -1; return tonelli(r,p); }
static inline int chi(I D,int p){ int r=md(D,p); if(!r) return 0;
  if(p<=SQMAX) return sqv[sqoff[pidx[p]]+r]==65535?-1:1; return jacobi((U)r,(U)p); }
static inline int invp(int x,int p){ if(p<=IVMAX) return ivv[ivoff[pidx[p]]+x]; return (int)powm(x,p-2,p); }
static I invmod(I a,I m){ I r0=m,r1=((a%m)+m)%m,s0=0,s1=1; while(r1){ I q=r0/r1, t=r0-q*r1; r0=r1; r1=t; t=s0-q*s1; s0=s1; s1=t; } return ((s0%m)+m)%m; }
static bool isEulerD(I D){ if(D>=0) return false; I q=-D; if(q%163) return false; I t=q/163, s=(I)sqrtl((long double)t); while(s*s>t)s--; while((s+1)*(s+1)<=t)s++; return s*s==t; }
static bool isSquare(I D){ if(D<0) return false; I s=(I)sqrtl((long double)D); while(s*s>D)s--; while((s+1)*(s+1)<=D)s++; return s*s==D; }

static void initTables(int L_, I X_, I T_, int PS){
  L=L_; X=X_; T=T_;
  primes.clear(); spf.clear(); pidx.clear(); sqoff.clear(); sqv.clear(); ivoff.clear(); ivv.clear();
  smallmask.clear(); smallp.clear(); gapp.clear(); scP.clear(); scIn.clear(); scRam.clear(); scSp.clear();
  long double Lm=L-1;
  Psieve=(int)sqrtl((long double)X); while((I)(Psieve+1)*(Psieve+1)<=X) Psieve++;
  // v4: дискретная граница |a|*(k^2-1)/4 <= X-T-1 (вещественная вершина может лежать между целыми)
  Umax=max<I>((I)ceill(4.0L*X/(Lm*Lm)), (I)floorl(4.0L*(X-T-1)/(Lm*Lm-1)))+4;
  if(Umax>=(1LL<<31)){ fprintf(stderr,"error: Umax=%lld is too large (needs < 2^31); use a larger L or a smaller X\n",Umax); exit(1); }
  SQMAX=(int)min<I>(65521, max<I>(max<I>(max<I>(Psieve,T),PS),min<I>(Umax,40000)));
  int PM=(int)max<I>(SQMAX,Umax)+1; spf.assign(PM+1,0);
  for(int i=2;i<=PM;i++) if(!spf[i]){ primes.push_back(i); for(I j=i;j<=PM;j+=i) if(!spf[j]) spf[j]=i; }
  NPS=0; pinvS.clear(); for(int p:primes){ if(p>Psieve) break; pinvS.push_back(1.0/p); NPS++; }
  PIL=0; while(PIL<NPS && primes[PIL]<=L) PIL++;
  pidx.assign(SQMAX+1,-1); for(size_t i=0;i<primes.size()&&primes[i]<=SQMAX;i++) pidx[primes[i]]=(int)i;
  sqoff.assign(primes.size(),0); { size_t tot=0; for(size_t i=0;i<primes.size()&&primes[i]<=SQMAX;i++){ sqoff[i]=(uint32_t)tot; tot+=primes[i]; } sqv.assign(tot,65535);
    for(size_t i=0;i<primes.size()&&primes[i]<=SQMAX;i++){ int p=primes[i]; for(I x=0;x<p;x++){ uint16_t &z=sqv[sqoff[i]+(x*x)%p]; if(z==65535) z=(uint16_t)x; } } }
  IVMAX=max(Psieve,PS); ivoff.assign(primes.size(),0); { size_t tot=0; for(size_t i=0;i<primes.size()&&primes[i]<=IVMAX;i++){ ivoff[i]=(uint32_t)tot; tot+=primes[i]; } ivv.assign(tot,0);
    for(size_t i=0;i<primes.size()&&primes[i]<=IVMAX;i++){ int p=primes[i]; for(int x=1;x<p;x++) ivv[ivoff[i]+x]=(uint16_t)powm(x,p-2,p); } }
  for(int p:primes){ if(p>L) break; smallp.push_back(p); }
  smallmask.assign(Umax+1,0); for(I u=1;u<=Umax;u++){ uint32_t m=0; for(size_t k=0;k<smallp.size();k++) if(u%smallp[k]==0) m|=1u<<k; smallmask[u]=m; }
  for(int p:primes){ if(p>T) break; if(p>L && p>2) gapp.push_back(p); }
  if(gapp.size()>32){ fprintf(stderr,"error: T=%lld is too large: %zu primes in (L, T], at most 32 are supported; use a smaller T\n",(long long)T,gapp.size()); exit(1); }
  // веса прогноза: log локального множителя окна длины L для простых в (L, PS]
  for(int p:primes){ if(p>PS) break; if(p<=L||p==2) continue;
    double base=-L*log(1.0-1.0/p); double sp=0; for(int d=1;d<p;d++) sp+=max(d-L,0)+max(p-d-L,0); sp/=(double)p*(p-1);
    scP.push_back(p); scIn.push_back(base); scRam.push_back(base+log((double)(p-L)/p)); scSp.push_back(base+(sp>0?log(sp):-50.0)); }
  lsv.assign(scP.size(),{}); scBest.assign(scP.size(),0);
  for(size_t i=0;i<scP.size();i++){ int p=scP[i]; lsv[i].assign(p,-50.0f); double best=scRam[i];
    for(int d=1;d<p;d++){ double sv=(double)(max(d-L,0)+max(p-d-L,0))/p; if(sv>0){ lsv[i][d]=(float)(scIn[i]+log(sv)); best=max(best,(double)lsv[i][d]); } }
    scBest[i]=best; }
  { vector<int> pix(Umax+1,-1); NPU=0; for(size_t i=0;i<primes.size()&&primes[i]<=Umax;i++){ pix[primes[i]]=(int)i; NPU=i+1; }
  rough.clear(); cOff.assign(Umax+2,0); comps.clear();
  for(I u=1;u<=Umax;u++){ cOff[u]=(uint32_t)comps.size();
    if((u&1) && smallmask[u]==0) rough.push_back(u);
    I v=u; while(v>1){ I q=spf[v]; I m=1; int f=0; while(v%q==0){ v/=q; m*=q; f++; }
      I co=u/m; I E=(I)((W)co*invmod(co%m,m)%u); comps.push_back({(uint32_t)m,(uint32_t)q,(uint32_t)E,((uint32_t)f<<27)|(uint32_t)pix[q]}); } }
  cOff[Umax+1]=(uint32_t)comps.size(); }
}
// прогноз (оценка) дискриминанта: чем больше, тем перспективнее
static double scoreD(I D){ double s=0; for(size_t i=0;i<scP.size();i++){ int c=chi(D,scP[i]); s+= c<0?scIn[i]:(c==0?scRam[i]:scSp[i]); } return s; }
// допустимость дискриминанта (строгие условия (1),(3) + исключения)
static bool admissibleD(I D){
  if(D==0) return false; int r4=md(D,4); if(r4==2||r4==3) return false; if((D&1) && md(D,8)!=5) return false;
  for(size_t k=1;k<smallp.size();k++){ if(chi(D,smallp[k])==1) return false; }
  if(isEulerD(D)||isSquare(D)) return false; return true; }
// v8.1: joint selection by score and |D| (option --rkey G, default off).
//   key(D) = score(D) - G*ln(r + E),  r = |D|(L-1)^2/(4X^2)  (r <= 1 for D<0, r <= 4 for D>0).
// Measured at L = 24, 28, 30: the chance that D carries a block grows like exp(0.8*score) and falls like
// r^-1.2 .. r^-1.5, so blocks are spread roughly evenly over ln|D| while a decade of |D| costs ten times more.
// With G = 0 the key is the score itself and every mode behaves exactly as in v8.
static double RKEY_G=0, RKEY_E=1e-3;
static inline double rOf(I D){ double k=(double)(L-1), A=(double)(D<0?-D:D); return A*k*k/(4.0*(double)X*(double)X); }
static string fmtG(double v){ char b[32]; snprintf(b,sizeof b,"%g",v); return b; }
static inline double keyD(I D){ double s=scoreD(D); if(RKEY_G>0) s-=RKEY_G*log(rOf(D)+RKEY_E); return s; }

// ============================ сбор результатов ============================
struct Run{ string line; I D,a,b,c,s,e; int core; I cs=0, ce=-1; };
static mutex outm; static vector<Run> RUNS;
static void report(const Run& r){ lock_guard<mutex> g(outm); RUNS.push_back(r); if(!QUIET){ fputs(r.line.c_str(),stdout); fflush(stdout);} }
struct Stats{ I wheel=0, goodD=0, skipped=0, skipPairs=0, ctrlD=0, du_mask=0, du_gap=0, du_pre=0, forms=0, sieved=0, runs=0; };


// v8: all solutions of x^2 = N (mod m), m = q^f, 0 <= N < m, appended to sol (any order).
// Replaces the brute-force loops over x < m used by v7 for q = 2 and for q | N. Write N = q^v N'.
//   v >= f: x = 0 mod q^ceil(f/2);  v odd (< f): none;  v = 2s even (< f): x = q^s y,
//   y^2 = N' (mod q^(f-2s)), y taken mod q^(f-s).
static void sqrtPP(I N, I q, int f, I m, vector<I>& sol){
  if(N==0){ int h=(f+1)/2; I step=1; for(int i=0;i<h;i++) step*=q; for(I x=0;x<m;x+=step) sol.push_back(x); return; }
  int v=0; I Np=N; while(Np%q==0){ Np/=q; v++; }
  if(v&1) return; int s=v/2, j=f-v; I qs=1; for(int i=0;i<s;i++) qs*=q; I mj=1; for(int i=0;i<j;i++) mj*=q;
  I Nj=Np%mj; I base[4]; int nb=0;
  if(q==2){
    if(j==1){ base[nb++]=1; }
    else if(j==2){ if(Nj%4!=1) return; base[nb++]=1; base[nb++]=3; }
    else { if(Nj%8!=1) return; U y=1; for(int i=3;i<j;i++) if((((U)y*y-(U)Nj)>>i)&1) y+=(U)1<<(i-1);
      I y0=(I)(y%(U)mj), h=mj/2; base[nb++]=y0; base[nb++]=mj-y0; base[nb++]=(y0+h)%mj; base[nb++]=(mj-y0+h)%mj; } }
  else { int t=sqrtp(Nj%q,(int)q); if(t<0) return; I x=t, mk=q;
    for(int k=1;k<j;k++){ mk*=q; I fx=(I)mulm(x,x,mk)-Nj%mk; if(fx<0) fx+=mk; I iv=invmod(2*x%mk,mk); x-=(I)mulm(fx,iv,mk); if(x<0) x+=mk; }
    base[nb++]=x; if(mj-x!=x) base[nb++]=mj-x; }
  for(int i=0;i<nb;i++) for(I t=0;t<qs;t++) sol.push_back(qs*(base[i]+t*mj)%m);
}

// ============================ корни b^2 = D (mod 4u) ============================
// Быстро: сначала проверка, что все простые делители u расщеплены/разветвлены; без выделений памяти.
// v3: корни через предвычисленные компоненты и идемпотенты u. Решаем x^2 = N (mod u),
// N = D (D нечётно, u нечётно) или N = D/4 (D чётно, u чётно); затем переводим x в нормализованное b.
static bool roots(I D, I u, vector<I>& bs){
  bs.clear(); bool odd=(D&1); I N=odd? D : D/4;
  uint32_t o0=cOff[u], o1=cOff[u+1]; int nc=(int)(o1-o0);
  // v8: per-thread memo of sqrt(N) mod q for the current N, indexed by the prime index of q.
  // A value is valid when its epoch equals the current one; -1: non-residue, -2: q | N.
  static thread_local vector<int>* pmr=nullptr; static thread_local vector<uint32_t>* pme=nullptr;
  static thread_local uint32_t ep=0; static thread_local I lastN=LLONG_MIN;
  if(!pmr){ pmr=new vector<int>; pme=new vector<uint32_t>; }
  if(pmr->size()<NPU){ pmr->assign(NPU,0); pme->assign(NPU,0); ep=0; lastN=LLONG_MIN; }
  if(N!=lastN){ lastN=N; if(++ep==0){ fill(pme->begin(),pme->end(),0u); ep=1; } }
  int* mr=pmr->data(); uint32_t* me=pme->data();
  static thread_local vector<I> *psol=nullptr; if(!psol) psol=new vector<I>; vector<I>& sol=*psol; sol.clear();
  int st[25];
  const Comp* C=comps.data()+o0;
  for(int i=0;i<nc;i++){ I m=C[i].m, q=C[i].q; int f=(int)(C[i].pf>>27); st[i]=(int)sol.size();
    if(q!=2 && f==1){                                   // the common case: an odd prime to the first power
      uint32_t pi=C[i].pf&((1u<<27)-1); int r;
      if(me[pi]==ep) r=mr[pi]; else { int Nq=md(N,(int)q); r = Nq? sqrtp(Nq,(int)q) : -2; mr[pi]=r; me[pi]=ep; }
      if(r==-1) return false;
      if(r==-2) sol.push_back(0); else { sol.push_back(r); if(q-r!=r) sol.push_back(q-r); }
      continue; }
    I Nm=((N%m)+m)%m;
    if(q==2){ sqrtPP(Nm,q,f,m,sol); }
    else if(Nm%q!=0){ int t=sqrtp(Nm,(int)q); if(t<0) return false; I x=t, mk=q;
      for(int k=1;k<f;k++){ mk*=q; I fx=(I)mulm(x,x,mk)-Nm%mk; if(fx<0) fx+=mk; I iv=invmod(2*x%mk,mk); x-=(I)mulm(fx,iv,mk); if(x<0) x+=mk; }
      sol.push_back(x); if(m-x!=x) sol.push_back(m-x); }
    else { sqrtPP(Nm,q,f,m,sol); }
    if((int)sol.size()==st[i]) return false; }
  st[nc]=(int)sol.size();
  // перебор сочетаний (CRT): x = sum sol_i E_i mod u
  int idx[24]={0}; if(nc==0){ bs.push_back(odd?1:0); return true; } // u==1
  const bool fast = u < (1<<26); const double uinv=1.0/(double)u;
  while(true){ U acc=0; for(int i=0;i<nc;i++){ U s0=(U)sol[st[i]+idx[i]], e=C[i].E; acc+= fast? mulD(s0,e,(U)u,uinv) : mulm(s0,e,(U)u); if(acc>=(U)u) acc-=u; } I x=(I)acc;
    I b; if(odd){ b=(x&1)? x : u-x; } else { I k=min(x,u-x); b=2*k; }
    bs.push_back(b);
    int i=0; while(i<nc){ idx[i]++; if(idx[i]<st[i+1]-st[i]) break; idx[i]=0; i++; } if(i==nc) break; }
  sort(bs.begin(),bs.end()); bs.erase(unique(bs.begin(),bs.end()),bs.end()); return !bs.empty();
}

// ============================ интервалы T < f(n) <= X ============================
static inline I fv(I a,I b,I c,I n){ return (I)((W)a*n*n+(W)b*n+c); }
static void intervals(I a,I b,I c, vector<pair<I,I>>& iv){
  iv.clear(); typedef long double R;
  auto rootsR=[&](I cc, R& r1, R& r2)->bool{ R disc=(R)b*b-4.0L*a*cc; if(disc<0) return false; R s=sqrtl(disc); R x1=(-b-s)/(2.0L*a), x2=(-b+s)/(2.0L*a); r1=min(x1,x2); r2=max(x1,x2); return true; };
  auto exact=[&](R l,R r,auto pred,I& lo,I& hi)->bool{ I m=rdI((l+r)/2); lo=flI(l); hi=clI(r);
    if(!pred(m)){ bool f=false; for(I n=lo-1;n<=hi+1;n++) if(pred(n)){ m=n; f=true; break; } if(!f) return false; }
    // v8: the integers with pred true form one interval containing m (f is convex or concave);
    // find its ends starting from the real roots instead of walking out from m one step at a time
    I A=clI(l); if(A>m) A=m; if(pred(A)){ while(pred(A-1)) A--; } else { while(!pred(A)) A++; }
    I B=flI(r); if(B<m) B=m; if(pred(B)){ while(pred(B+1)) B++; } else { while(!pred(B)) B--; }
    lo=A; hi=B; return true; };
  R x1,x2,y1,y2; I blo,bhi,elo,ehi;
  if(a>0){ if(!rootsR(c-X,x1,x2)) return; if(!exact(x1,x2,[&](I n){return fv(a,b,c,n)<=X;},blo,bhi)) return;
    bool ex = rootsR(c-T,y1,y2) && exact(y1,y2,[&](I n){return fv(a,b,c,n)<=T;},elo,ehi);
    if(!ex){ iv.push_back({blo,bhi}); } else { if(elo-1>=blo) iv.push_back({blo,min(bhi,elo-1)}); if(bhi>=ehi+1) iv.push_back({max(blo,ehi+1),bhi}); } }
  else { if(!rootsR(c-T,y1,y2)) return; if(!exact(y1,y2,[&](I n){return fv(a,b,c,n)>T;},blo,bhi)) return;
    bool ex = rootsR(c-X,x1,x2) && exact(x1,x2,[&](I n){return fv(a,b,c,n)>X;},elo,ehi);
    if(!ex){ iv.push_back({blo,bhi}); } else { if(elo-1>=blo) iv.push_back({blo,min(bhi,elo-1)}); if(bhi>=ehi+1) iv.push_back({max(blo,ehi+1),bhi}); } }
  size_t k=0; for(auto p:iv) if(p.second-p.first+1>=L) iv[k++]=p; iv.resize(k);
}

// ============================ решето по окнам одной формы ============================
static void form(I D, I a, I b, I c, Stats& st){
  st.forms++;
  static thread_local vector<pair<I,I>> *piv=nullptr,*psegs=nullptr,*pnsegs=nullptr; static thread_local vector<I>* pcuts=nullptr;
  if(!piv){ piv=new vector<pair<I,I>>; psegs=new vector<pair<I,I>>; pnsegs=new vector<pair<I,I>>; pcuts=new vector<I>; }
  auto& iv=*piv; auto& segs=*psegs; auto& nsegs=*pnsegs; auto& cuts=*pcuts;
  intervals(a,b,c,iv); if(iv.empty()) return;
  I u=a>0?a:-a; segs.clear();
  for(auto [lo,hi]:iv){
    if(b%u==0){ I k=-b/a; I h1=(I)floorl((long double)k/2), h2=(I)ceill((long double)k/2);
      if(min(hi,h1)-lo+1>=L) segs.push_back({lo,min(hi,h1)}); if(hi-max(lo,h2)+1>=L) segs.push_back({max(lo,h2),hi}); }
    else segs.push_back({lo,hi}); }
  // v8: D mod p and sqrt(D) mod p are cached per thread for the current D (epoch-stamped)
  static thread_local vector<int> *pdp=nullptr,*pdt=nullptr; static thread_local vector<uint32_t>* pde=nullptr; static thread_local uint32_t dep=0; static thread_local I lastD=LLONG_MIN;
  if(!pdp){ pdp=new vector<int>; pdt=new vector<int>; pde=new vector<uint32_t>; }
  if(pdp->size()<NPS){ pdp->assign(NPS,0); pdt->assign(NPS,0); pde->assign(NPS,0); dep=0; lastD=LLONG_MIN; }
  if(D!=lastD){ lastD=D; if(++dep==0){ fill(pde->begin(),pde->end(),0u); dep=1; } }
  // v8.1: start at the first prime > L (the loop used to skip the primes <= L one by one for every form: 5.6% of the instructions in processD at L = 41)
  for(size_t pi=PIL; pi<NPS && !segs.empty(); pi++){
    int p=primes[pi]; double pinv=pinvS[pi];
    int ap=mdF(a,p,pinv), bp=mdF(b,p,pinv), cp=mdF(c,p,pinv); int r1=-1,r2=-1;
    if(!ap){ if(!bp) continue; r1=mdF(-(I)cp*invp(bp,p),p,pinv); }
    else { int Dp,t; if((*pde)[pi]==dep){ Dp=(*pdp)[pi]; t=(*pdt)[pi]; } else { Dp=md(D,p); t=Dp? sqrtp(D,p):0; (*pdp)[pi]=Dp; (*pdt)[pi]=t; (*pde)[pi]=dep; }
      int i2a=invp(2*ap%p,p);
      if(!Dp) r1=mdF(-(I)bp*i2a,p,pinv); else { if(t<0) continue; r1=mdF((I)(p-bp+t)*i2a,p,pinv); r2=mdF((I)(2*p-bp-t)*i2a,p,pinv); } }
    nsegs.clear();
    for(auto [s,e]:segs){ cuts.clear();
      for(int r:{r1,r2}){ if(r<0) continue; for(I n=s+mdF(r-s,p,pinv); n<=e; n+=p){ if(p>T && fv(a,b,c,n)==p) continue; cuts.push_back(n);} }
      if(r2>=0) sort(cuts.begin(),cuts.end());
      I prev=s; for(I n:cuts){ if(n-prev>=L) nsegs.push_back({prev,n-1}); prev=n+1; } if(e-prev+1>=L) nsegs.push_back({prev,e}); }
    segs.swap(nsegs);
  }
  if(segs.empty()) return;
  st.sieved++;
  for(auto [s,e]:segs){
    set<I> seen; for(I n=s;n<=e;n++) seen.insert(fv(a,b,c,n));
    if((I)seen.size()!=e-s+1) continue;
    I S=s,E=e; auto good=[&](I n){ I v=fv(a,b,c,n); return v>1 && !seen.count(v) && isprime64((U)v); };
    while(good(S-1)){ seen.insert(fv(a,b,c,S-1)); S--; } while(good(E+1)){ seen.insert(fv(a,b,c,E+1)); E++; }
    I mn=LLONG_MAX,mx=LLONG_MIN; for(I n=S;n<=E;n++){ I v=fv(a,b,c,n); mn=min(mn,v); mx=max(mx,v);}
    st.runs++; char buf[400];
    snprintf(buf,sizeof buf,"run core=%lld full=%lld D=%lld a=%lld b=%lld c=%lld core_n=%lld..%lld full_n=%lld..%lld min=%lld max=%lld%s\n",
      e-s+1,E-S+1,D,a,b,c,s,e,S,E,mn,mx,CTRL?" ctrl=1":"");
    { Run rr{buf,D,a,b,c,S,E,(int)(e-s+1)}; rr.cs=s; rr.ce=e; report(rr); }
  }
}

// ============================ обработка одного дискриминанта ============================
struct Col{ float ds, ps; int nv; };
static void processD(I D, Stats& st, double pthr=-1e18, vector<Col>* col=nullptr, float dsv=0){
  bool pairMode = (pthr>-1e17) || col;
  int nsc=(int)scP.size(); static thread_local int *spI=nullptr,*spT=nullptr,*rmI=nullptr; if(!spI){ spI=new int[1024]; spT=new int[1024]; rmI=new int[1024]; }
  int nsp=0, nrm=0; double base=0;
  if(pairMode){ for(int i=0;i<nsc;i++){ int c=chi(D,scP[i]);
      if(c<0) base+=scIn[i]; else if(c==0){ rmI[nrm++]=i; } else { spI[nsp]=i; spT[nsp]=sqrtp(D,scP[i]); nsp++; } } }
  st.goodD++;
  uint32_t ram=0; I Rodd=1; bool even=!(D&1); if(even) ram|=1;
  for(size_t k=1;k<smallp.size();k++){ int p=smallp[k]; if(D%p==0){ ram|=1u<<k; Rodd*=p; } }
  int gp[32], gt[32], ng=0; for(int p:gapp){ int t=sqrtp(D,p); if(t>0){ gp[ng]=p; gt[ng]=t; ng++; } }
  struct Sh{ int sign; I lo,hi; }; Sh sh[4]; int nsh=0; typedef long double R; R Lm=L-1, Xr=X, Tr=T;
  R K=2.0L*(Xr-Tr)/Lm;
  if(D<0){ R Ad=-(R)D; R disc=4*Xr*Xr-Ad*Lm*Lm; if(disc>=0){ R s=sqrtl(disc); sh[nsh++]={1,(I)floorl((2*Xr-s)/(Lm*Lm))-1,(I)ceill((2*Xr+s)/(Lm*Lm))+1}; } }
  else { R Dr=(R)D;
    auto fc=[&](R u){ return sqrtl(Dr+4*u*Xr)+sqrtl(Dr+4*u*Tr); };
    I ucv=0; if(fc(1)<=K*1.0001L+1){ I lo=1,hi=(I)(Xr/(Lm*Lm))+3; while(lo<hi){ I m=(lo+hi+1)/2; if(fc(m)<=K*1.0001L+1) lo=m; else hi=m-1; } ucv=lo+1; sh[nsh++]={1,1,ucv}; }
    { // v4: блок, перекрывающий «щель» между корнями, в которой нет целых точек
      I us=(I)floorl(2*Tr+sqrtl(4*Tr*Tr+Dr))-1; if(us<=ucv) us=ucv+1; if(us<1) us=1; if(us<=Umax) sh[nsh++]={1,us,Umax}; }
    I q=(I)ceill(Dr/(4*Xr));
    auto fa=[&](R u){ return u*u*Lm*Lm+4*u*Tr <= Dr*1.0001L+4*u+Lm*Lm; };
    I uA=0; { I lo=0,hi=(I)(sqrtl(Dr)/Lm)+3; while(lo<hi){ I m=(lo+hi+1)/2; if(m==0||fa(m)) lo=m; else hi=m-1; } uA=lo; }
    auto ff=[&](R u){ R d1=Dr-4*u*Tr, d2=Dr-4*u*Xr; if(d1<0) d1=0; if(d2<0) d2=0; return sqrtl(d1)+sqrtl(d2) <= K*1.0001L+2; };
    I uB=q; { I lo=1,hi=max<I>(1,q-1); if(q>1 && ff(hi)){ while(lo<hi){ I m=(lo+hi)/2; if(ff(m)) hi=m; else lo=m+1; } uB=lo; } }
    I q2=(I)floorl(Dr/(4*Xr+(long double)Umax)); // v4: вершина между целыми: D <= u(4X+u)
    I ulo=min(uB,min(q,max<I>(1,q2))); if(uA>=1) sh[nsh++]={-1,max<I>(1,ulo-1),uA+1};
  }
  static thread_local vector<char>* okkp=nullptr; if(!okkp) okkp=new vector<char>[32]; vector<char>* okk=okkp; double fr[32]; (void)fr; I W0=0;
  for(int i=0;i<nsh;i++) W0+=max<I>(0,min<I>(Umax,sh[i].hi)-max<I>(1,sh[i].lo)+1);
  for(int k=0;k<ng;k++){ int p=gp[k]; okk[k].assign(p,0); okk[k][0]=1; int cnt=1;
    for(int x=1;x<p;x++){ int d=(int)((I)gt[k]*invp(x,p)%p); if(max(d,p-d)-1>=L){ okk[k][x]=1; cnt++; } } fr[k]=(double)cnt/p; }
  // v3: u = s*m, где s — число с ровно теми малыми простыми, что разветвлены (и 2 при чётном D), m — из списка L-гладко-свободных
  int rp[16], nrp=0; if(even) rp[nrp++]=2; for(size_t k=1;k<smallp.size();k++) if(ram>>k&1) rp[nrp++]=smallp[k];
  static thread_local vector<I> *pS=nullptr; if(!pS) pS=new vector<I>; vector<I>& S=*pS; S.clear();
  I hiAll=0; for(int i=0;i<nsh;i++) hiAll=max(hiAll,min<I>(Umax,sh[i].hi));
  { I base=1; for(int i=0;i<nrp;i++) base*=rp[i];
    if(base<=hiAll){ S.push_back(base); for(int i=0;i<nrp;i++){ size_t n0=S.size(); for(size_t j=0;j<n0;j++){ I v=S[j]; while((v*=rp[i])<=hiAll) S.push_back(v); } } } }
  static thread_local vector<I>* pbs=nullptr; if(!pbs) pbs=new vector<I>; vector<I>& bs=*pbs;
  for(int si=0;si<nsh;si++){ Sh sh0=sh[si]; I lo=max<I>(1,sh0.lo), hi=min<I>(Umax,sh0.hi); if(lo>hi) continue;
    for(I sv:S){ if(sv>hi) continue; I mlo=(lo+sv-1)/sv, mhi=hi/sv;
      auto it=lower_bound(rough.begin(),rough.end(),mlo);
      // v8: candidates that pass the cheap filters are processed in batches of 16; the cOff[] and comps[]
      // records of a batch are prefetched first (they live in tables of tens of MB, and the first touch
      // of comps[] was the single hottest line of v7/v8 profiles). Order and results are unchanged.
      // v8: candidates that pass the cheap filters are processed in batches of 16; the cOff[] and comps[]
      // records of a batch are prefetched first (they live in tables of tens of MB, and the first touch
      // of comps[] was the single hottest line of the v7 profile). Order and results are unchanged.
      I ubuf[16]; double pbuf[16]; int nb=0;
      auto flush=[&](){
        for(int j=0;j<nb;j++) __builtin_prefetch(&cOff[ubuf[j]]);
        for(int j=0;j<nb;j++){ const Comp* cp=comps.data()+cOff[ubuf[j]]; __builtin_prefetch(cp); __builtin_prefetch(cp+3); }
        for(int j=0;j<nb;j++){ I u=ubuf[j]; double ps=pbuf[j];
          if(!roots(D,u,bs)) continue; st.du_pre++;
          if(col){ int nv=0; for(I b:bs){ I c=((I)b*b-D)/(4*u); if(sh0.sign<0) c=-c; if(!(c&1)) continue; if(std::gcd(std::gcd(u,b),c<0?-c:c)!=1) continue; nv++; } if(nv) col->push_back({dsv,(float)ps,nv}); continue; }
          for(I b:bs){ I num=(I)b*b-D; I c=num/(4*u); if(sh0.sign<0) c=-c; if(!(c&1)) continue;
            if(std::gcd(std::gcd(u,b),c<0?-c:c)!=1) continue;
            form(D,sh0.sign*u,b,c,st); } }
        nb=0; };
      for(; it!=rough.end() && *it<=mhi; ++it){ I u=sv*(*it); st.du_mask++;
        bool ok=true; for(int k=0;k<ng;k++){ if(!okk[k][u%gp[k]]){ok=false;break;} }
        if(!ok) continue; st.du_gap++;
        double ps=0;
        if(pairMode){ ps=base;
          for(int j=0;j<nrm;j++){ int i=rmI[j]; ps+= (u%scP[i])? scRam[i] : scIn[i]; }
          for(int j=0;j<nsp;j++){ int i=spI[j], pp=scP[i]; int up=(int)(u%pp); if(!up){ ps+=scRam[i]; continue; } ps+=lsv[i][(int)((I)spT[j]*invp(up,pp)%pp)]; }
          if(!col && ps<pthr){ st.skipPairs++; continue; } }
        ubuf[nb]=u; pbuf[nb]=ps; if(++nb==16) flush(); }
      flush(); } }
}

// ============================ режимы search / top ============================
struct SearchOpt{ int L=0; I X=0, T=-1; int threads=0; bool neg=true,pos=true; I dlo=0, dhi=-1;
  bool targeted=false; bool rankPair=false; double smax=NAN; double topPct=5; double thr=NAN; double dthr=NAN; double prePct=-1; I sample=-1; int PS=400; U seed=12345; int progress=40; };

// Двухступенчатый порог: (1) по прогнозу D оставляем лучшие prePct% дискриминантов,
// (2) среди их пар (D,a) — порог по прогнозу пары так, чтобы осталось topPct% всех форм.
static pair<double,double> estimateThresholdPair(const SearchOpt& o, I DnegMax, I DposMax){
  mt19937_64 rng(o.seed); I want=o.sample>0?o.sample:20000; vector<Col> col; vector<double> dsAll; Stats dummy; I got=0;
  double wn=o.neg?(double)DnegMax:0, wp=o.pos?(double)DposMax:0; uniform_real_distribution<double> uni(0,wn+wp);
  I tries=0; while(got<want && tries<2000000000LL){ tries++;
    double z=uni(rng); I D; if(z<wn){ D=-(I)(3+rng()%(U)(DnegMax-2)); } else { D=(I)(3+rng()%(U)(DposMax-2)); }
    if(!admissibleD(D)) continue; got++; double ds=keyD(D); dsAll.push_back(ds); processD(D,dummy,-1e18,&col,(float)ds); }
  if(dsAll.empty()||col.empty()) return {-1e18,-1e18};
  double pre = o.prePct>0? o.prePct : min(100.0, 5.0*o.topPct);
  sort(dsAll.begin(),dsAll.end()); size_t k=(size_t)floor((1.0-pre/100.0)*dsAll.size()); if(k>=dsAll.size()) k=dsAll.size()-1; double dthr = pre>=100? -1e18 : dsAll[k];
  double tot=0; for(auto& c:col) tot+=c.nv;
  vector<Col> in; for(auto& c:col) if(c.ds>=dthr) in.push_back(c);
  sort(in.begin(),in.end(),[](const Col&x,const Col&y){return x.ps>y.ps;});
  double acc=0, lim=tot*o.topPct/100.0, pthr=-1e18;
  for(auto& c:in){ acc+=c.nv; if(acc>=lim){ pthr=c.ps; break; } }
  return {dthr,pthr};
}
static double estimateThreshold(const SearchOpt& o, I DnegMax, I DposMax){
  mt19937_64 rng(o.seed); I want=o.sample>0?o.sample:100000; vector<double> sc; sc.reserve(want);
  double wn=o.neg?(double)DnegMax:0, wp=o.pos?(double)DposMax:0; uniform_real_distribution<double> uni(0,wn+wp);
  I tries=0; while((I)sc.size()<want && tries<2000000000LL){ tries++;
    double z=uni(rng); I D; if(z<wn){ D=-(I)(3+rng()%(U)(DnegMax-2)); } else { D=(I)(3+rng()%(U)(DposMax-2)); }
    if(!admissibleD(D)) continue; sc.push_back(keyD(D)); }
  if((I)sc.size()<want) fprintf(stderr,"warning: only %llu admissible samples found\n",(unsigned long long)sc.size());
  if(sc.empty()) return -1e18;
  sort(sc.begin(),sc.end()); size_t k=(size_t)floor((1.0-o.topPct/100.0)*sc.size()); if(k>=sc.size()) k=sc.size()-1; return sc[k];
}

static Stats runSearch(SearchOpt o){
  if(o.T<0) o.T=2*o.L+1; if(o.threads<=0) o.threads=max(1u,thread::hardware_concurrency());
  initTables(o.L,o.X,o.T,o.PS);
  long double Lm=L-1; I DnegMax=(I)floorl(4.0L*X*X/(Lm*Lm))+1, DposMax=max<I>((I)floorl(16.0L*X*X/(Lm*Lm)*1.001L)+4*X*T/(I)(Lm*Lm)+1000, 4*Umax*X+Umax*Umax+1000);
  I Dlo=o.dlo, Dhi=o.dhi<0?max(DnegMax,DposMax):o.dhi;
  double thr=-1e18;
  double dthr=-1e18; if(!std::isnan(o.dthr)) dthr=o.dthr;
  if(o.targeted){ if(!std::isnan(o.thr)) thr=o.thr;
    else if(o.rankPair){ auto pr=estimateThresholdPair(o,DnegMax,DposMax); dthr=pr.first; thr=pr.second;
      fprintf(stderr,"thresholds: D-score >= %.6f, pair-score >= %.6f  (rank=pair, top %.3g%% of forms; for later chunks pass --dscore %.6f --score %.6f)\n",dthr,thr,o.topPct,dthr,thr); }
    else { thr=estimateThreshold(o,DnegMax,DposMax);
      if(RKEY_G>0) fprintf(stderr,"key threshold = %.6f  (rank=delta, key = score - %g*ln(r+%g): top %.3g%% of admissible D; for later chunks pass --rkey %g --score %.6f)\n",thr,RKEY_G,RKEY_E,o.topPct,RKEY_G,thr);
      else fprintf(stderr,"score threshold = %.6f  (rank=delta: top %.3g%% of admissible D; for later chunks pass --score %.6f)\n",thr,o.topPct,thr); } }
  if(o.targeted && RKEY_G>0) fprintf(stderr,"selection by key = score - %g*ln(r + %g), r = |D|*(L-1)^2/(4X^2)\n",RKEY_G,RKEY_E);
  I M=4; vector<I> wh{0,1};
  for(int p:{3,5,7,11,13,17,19}){ if(p>L) break; vector<I> nw; for(I j=0;j<p;j++) for(I r:wh){ I t=r+j*M; int rr=(int)(t%p); if(rr==0||sqrtp(rr,p)<0) nw.push_back(t);} M*=p; wh.swap(nw); }
  sort(wh.begin(),wh.end());
  fprintf(stderr,"mode=%s L=%d X=%lld T=%lld Psieve=%d Umax=%lld DnegMax=%lld DposMax=%lld range=(%lld,%lld] sign=%s threads=%d\n",
    o.targeted?"top":"search",L,X,T,Psieve,Umax,DnegMax,DposMax,Dlo,Dhi,o.neg&&o.pos?"both":(o.neg?"neg":"pos"),o.threads);
  I negHi=min(DnegMax,Dhi), posHi=min(DposMax,Dhi);
  I startB = o.neg ? -((negHi/M)+1)*M : 0; I endB = o.pos ? posHi : 0;
  // v8: blocks of the wheel whose D all have |D| <= Dlo are not visited at all
  // (v7 walked through them and skipped every D one by one).
  I negEnd = -M; { I c=-((Dlo/M)+1)*M; if(c<negEnd) negEnd=c; }       // last negative base with base < -Dlo
  I nNeg = (o.neg && startB<=negEnd) ? (negEnd-startB)/M+1 : 0;
  I posStart = max<I>(0,(Dlo/M)*M); I nPos = (endB>=posStart) ? (endB-posStart)/M+1 : 0;
  atomic<I> nxt{0}; vector<Stats> stt(o.threads); vector<thread> pool; auto t0=chrono::steady_clock::now();
  atomic<I> done{0}; I total=max<I>(1,nNeg+nPos); int NP=max(1,o.progress);
  for(int t=0;t<o.threads;t++) pool.emplace_back([&,t]{ Stats& st=stt[t];
    for(I idx;(idx=nxt.fetch_add(1))<nNeg+nPos;){ I base = idx<nNeg ? startB+idx*M : posStart+(idx-nNeg)*M;
      for(I r:wh){ I D=base+r; if(D==0) continue; I A=D<0?-D:D; if(A<=Dlo) continue;
        if(D<0){ if(!o.neg||A>negHi) continue; } else { if(!o.pos||A>posHi) continue; }
        st.wheel++;
        if(D&1){ if(md(D,8)!=5) continue; }
        bool ok=true; for(size_t k=8;k<smallp.size();k++){ if(chi(D,smallp[k])==1){ok=false;break;} }
        if(!ok) continue;
        if(isEulerD(D)||isSquare(D)) continue;
        if(o.targeted && !o.rankPair){
          double scD=keyD(D);
          if(!std::isnan(o.smax) && scD>=o.smax){ st.skipped++; continue; } // полоса: уже пройдено более строгим порогом
          if(scD<thr){
            // контрольная случайная доля из НЕотобранных D (детерминированно по D): честное сравнение с отбором
            if(CTRLP>0){ U h=(U)D*0x9E3779B97F4A7C15ULL; h^=h>>31; h*=0xBF58476D1CE4E5B9ULL; h^=h>>29; if((double)(h>>11)/9007199254740992.0 < CTRLP/100.0){ st.ctrlD++; CTRL=true; processD(D,st); CTRL=false; continue; } }
            st.skipped++; continue; }
          processD(D,st); }
        else if(o.targeted){ if(dthr>-1e17 && keyD(D)<dthr){ st.skipped++; continue; } processD(D,st,thr,nullptr); }
        else processD(D,st);
      }
      I dn=++done; if(!QUIET && dn%max<I>(1,total/NP)==0){ double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); fprintf(stderr,"progress %.1f%% %.0fs\n",100.0*dn/total,el); }
    }});
  for(auto& th:pool) th.join();
  Stats S; for(auto& s:stt){ S.wheel+=s.wheel; S.goodD+=s.goodD; S.skipped+=s.skipped; S.skipPairs+=s.skipPairs; S.ctrlD+=s.ctrlD; S.du_mask+=s.du_mask; S.du_gap+=s.du_gap; S.du_pre+=s.du_pre; S.forms+=s.forms; S.sieved+=s.sieved; S.runs+=s.runs; }
  double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
  if(!QUIET){ if(o.targeted) printf("STATS mode=top rank=%s L=%d X=%lld T=%lld %s>=%.6f%s wheel_D=%lld searched_D=%lld (control_D=%lld) skipped_D=%lld skipped_pairs=%lld (D,u)=%lld forms=%lld runs=%lld seconds=%.2f\n",
      o.rankPair?"pair":"delta",L,X,T,RKEY_G>0?"key":"score",thr,RKEY_G>0?(" rkey="+fmtG(RKEY_G)+" reps="+fmtG(RKEY_E)).c_str():"",S.wheel,S.goodD,S.ctrlD,S.skipped,S.skipPairs,S.du_pre,S.forms,S.runs,el);
    else printf("STATS L=%d X=%lld T=%lld wheel_D=%lld good_D=%lld (D,u)_mask=%lld (D,u)_gap=%lld (D,u)_roots=%lld forms=%lld forms_with_run=%lld runs=%lld seconds=%.2f\n",
      L,X,T,S.wheel,S.goodD,S.du_mask,S.du_gap,S.du_pre,S.forms,S.sieved,S.runs,el); fflush(stdout); }
  return S;
}

// ============================ режим anchor ============================
static size_t runAnchor(int L_, I X_, int TH, I T_){
  int Lr=L_; I Xr=X_; I Tr=T_<0?2*Lr+1:T_; if(TH<=0) TH=max(1u,thread::hardware_concurrency());
  auto t0=chrono::steady_clock::now();
  vector<uint64_t> comp((Xr>>7)+2,0); auto setc=[&](I v){ comp[v>>7]|=1ULL<<((v>>1)&63); };
  for(I i=3;i*i<=Xr;i+=2) if(!((comp[i>>7]>>((i>>1)&63))&1)) for(I j=i*i;j<=Xr;j+=2*i) setc(j);
  auto isP=[&](I v){ if(v<3||v>Xr||!(v&1)) return false; return !((comp[v>>7]>>((v>>1)&63))&1); };
  vector<int> fp; for(int p=3;2*p<=Lr;p+=2){ bool ok=1; for(int q=3;q*q<=p;q+=2) if(p%q==0) ok=0; if(ok) fp.push_back(p); }
  vector<int> vs; for(I v=3; v<=Tr; v+=2){ bool ok=1; for(I q=3;q*q<=v;q+=2) if(v%q==0) ok=0; if(ok && 2*v>Lr) vs.push_back((int)v); }
  vector<vector<char>> nr(fp.size()); for(size_t k=0;k<fp.size();k++){ int p=fp[k]; nr[k].assign(p*p*p,0);
    for(int a=0;a<p;a++) for(int b=0;b<p;b++) for(int v=0;v<p;v++){ bool ok=1; for(int n=0;n<p;n++) if((a*n*n+b*n+v)%p==0){ok=0;break;} nr[k][(a*p+b)*p+v]=ok; } }
  int h=Lr/2, h2=(Lr-1)/2;
  vector<array<I,3>> items; for(int sg:{1,-1}) for(int v:vs){ I umax = sg>0 ? (Xr+(I)v*Lr)/((I)h*(h-1))+1 : (Xr+v)/((I)h2*(Lr-1-h2))+1; for(I u=1;u<=umax;u++) items.push_back({sg,v,u}); }
  atomic<size_t> nxt{0}; vector<thread> pool; atomic<long long> tested{0}; size_t before=RUNS.size();
  for(int t=0;t<TH;t++) pool.emplace_back([&]{ long long cnt=0;
    for(size_t it;(it=nxt++)<items.size();){ I sg=items[it][0], v=items[it][1], u=items[it][2]; I a=sg*u;
      pair<I,I> br[2]; int nbr=0;
      if(sg>0){ I b2=(Xr-v-u*(I)(Lr-1)*(Lr-1))/(Lr-1); br[nbr++]={0,max(u+v-2,b2)}; }
      else { if(u<=v-2) br[nbr++]={0,v-2-u}; I blo=max<I>(0,u*(Lr-1)-(v-2)/(Lr-1)-1), bhi=(Xr-v+u*(I)(Lr-1)*(Lr-1))/(Lr-1); if(blo<=bhi) br[nbr++]={blo,bhi}; }
      for(int bi=0;bi<nbr;bi++) for(I b=br[bi].first;b<=br[bi].second;b++){
        bool ok=1; for(size_t k=0;k<fp.size();k++){ int p=fp[k]; int ap=(int)(((a%p)+p)%p), bp=(int)(b%p), vp=(int)(v%p); if(!nr[k][(ap*p+bp)*p+vp]){ok=0;break;} }
        if(!ok) continue; cnt++;
        auto f=[&](I n){ return a*n*n+b*n+v; };
        I lo=0, hi=0; while(hi<4*Lr && isP(f(hi+1))) hi++; while(lo>-4*Lr && isP(f(lo-1))) lo--;
        if(hi-lo+1<Lr) continue;
        if(b%u==0){ I k=-b/a; I h1=(I)floor(k/2.0), hh=(I)ceil(k/2.0); I bl=-1, nlo=lo, nhi=hi;
          if(0<=h1){ I x=lo, y=min(hi,h1); if(y-x+1>bl){ bl=y-x+1; nlo=x; nhi=y; } }
          if(0>=hh){ I x=max(lo,hh), y=hi; if(y-x+1>bl){ bl=y-x+1; nlo=x; nhi=y; } }
          lo=nlo; hi=nhi; }
        if(hi-lo+1>=Lr){ I D=b*b-4*a*v; char buf[300];
          snprintf(buf,sizeof buf,"anchor run=%lld D=%lld a=%lld b=%lld c=%lld n=%lld..%lld euler=%d\n",hi-lo+1,D,a,b,(I)v,lo,hi,(int)isEulerD(D));
          { Run rr{buf,D,a,b,(I)v,lo,hi,(int)(hi-lo+1)}; rr.cs=lo; rr.ce=hi; report(rr); } }
      } }
    tested+=cnt; });
  for(auto& t:pool) t.join();
  double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
  size_t found=RUNS.size()-before;
  if(!QUIET){ printf("ANCHOR_STATS L=%d X=%lld T=%lld items=%llu tested=%lld runs=%llu seconds=%.2f\n",Lr,Xr,Tr,(unsigned long long)items.size(),(long long)tested,(unsigned long long)found,el); fflush(stdout); }
  return found;
}

// ============================ режимы check / info ============================
static int firstSplit(I D){ for(int p=3;p<1000000;p+=2){ bool pr=true; for(int q=3;q*q<=p;q+=2) if(p%q==0){pr=false;break;} if(!pr) continue; if(D%p && powm(md(D,p),(p-1)/2,p)==1) return p; } return -1; }
static int runCheck(I a,I b,I c,I N){
  if(a==0){ fprintf(stderr,"a must be nonzero\n"); return 1; }
  I D=b*b-4*a*c; vector<char> P(2*N+1); for(I n=-N;n<=N;n++){ I v=fv(a,b,c,n); P[n+N]= v>1 && isprime64((U)v); }
  vector<pair<I,I>> segs; I u=a>0?a:-a;
  if(b%u==0){ I k=-b/a; I h1=(I)floor(k/2.0), hh=(I)ceil(k/2.0); segs.push_back({-N,min(N,h1)}); segs.push_back({max(-N,hh),N}); } else segs.push_back({-N,N});
  vector<pair<I,I>> runs; for(auto [lo,hi]:segs){ I n=lo; while(n<=hi){ if(!P[n+N]){n++;continue;} I s=n; while(n<=hi&&P[n+N]) n++; runs.push_back({s,n-1}); } }
  sort(runs.begin(),runs.end(),[](auto x,auto y){return x.second-x.first>y.second-y.first;});
  printf("f(n) = %lld n^2 %+lld n %+lld,  D = %lld,  Euler family: %s,  first split odd prime: %d\n",a,b,c,D,isEulerD(D)?"YES":"no",firstSplit(D));
  printf("longest runs of distinct positive primes for n in [%lld,%lld]:\n",-N,N);
  for(size_t i=0;i<runs.size()&&i<3;i++){ auto [s,e]=runs[i]; I mn=LLONG_MAX,mx=0; for(I n=s;n<=e;n++){ I v=fv(a,b,c,n); mn=min(mn,v); mx=max(mx,v);} 
    printf("  length %lld : n = %lld..%lld , values %lld..%lld ; neighbours f(%lld)=%lld f(%lld)=%lld\n",e-s+1,s,e,mn,mx,s-1,fv(a,b,c,s-1),e+1,fv(a,b,c,e+1)); }
  if(!runs.empty()){ auto [s,e]=runs[0]; printf("  same block from m=0:  %lld m^2 %+lld m %+lld , m = 0..%lld\n",a,2*a*s+b,fv(a,b,c,s),e-s); }
  return 0;
}
static int runInfo(I D,int Lr,int PS,I Xinfo){
  initTables(Lr, 1000000, 2*Lr+1, PS);
  printf("D = %lld\n  Euler family: %s ; square: %s ; first split odd prime: %d\n",D,isEulerD(D)?"YES":"no",isSquare(D)?"yes":"no",firstSplit(D));
  printf("  (D/p) for odd p <= 200  ( - inert, 0 ramified, + split ):\n  ");
  for(int p=3;p<=200;p+=2){ bool pr=true; for(int q=3;q*q<=p;q+=2) if(p%q==0){pr=false;break;} if(!pr) continue; int c=chi(D,p); printf("%d%c ",p,c<0?'-':(c==0?'0':'+')); }
  printf("\n  admissible for L=%d (strict local conditions): %s\n  score for L=%d (primes %d..%d): %.4f\n",Lr,admissibleD(D)?"yes":"NO",Lr,Lr+1,PS,scoreD(D));
  if(Xinfo>0){ L=Lr; X=Xinfo; double r=rOf(D); printf("  at X=%lld: r = |D|(L-1)^2/(4X^2) = %.6g ; key = score - %g*ln(r+%g) = %.4f%s\n",(long long)Xinfo,r,RKEY_G>0?RKEY_G:1.5,RKEY_E,scoreD(D)-(RKEY_G>0?RKEY_G:1.5)*log(r+RKEY_E),RKEY_G>0?"":"  (G=1.5 shown; pass --rkey to change)"); }
  return 0;
}


// ============================ режим census: перепись по высоте (алгоритм с осью B) ============================
// Независимый от search алгоритм (идея и первая реализация — ChatGPT, height_census/census.cpp; здесь —
// переносимая версия без AVX-512). Окно нормализуется к n=0..k (k=L-1) и отражается так, что B=f(k)-f(0)>0:
//   f(n) = a*n*(n-k) + B*n + c,   b = B - a*k.
// Все значения нечётны (L>=4), лежат в [vmin, X], наибольшее — не меньше lower.
// Границы: |a|*floor(k^2/4) <= X-vmin, k*B <= X-vmin. Повтор значений <=> a|B и |B/a| <= k-1.
// Простые хранятся битами по нечётным числам, разбитыми на M=105 классов; для каждого B заранее строятся
// маски пар позиций (i, k-i): f(k-i)-f(i) = (k-2i)B не зависит от a и c. Пересечение пяти масок даёт кандидатов
// с 10 простыми значениями, остальные позиции проверяются по таблице. Вероятностных проверок нет.
struct Win{ I a,b,c,D,mn,mx; };
static vector<Win> WINS;
static vector<uint64_t> ODDP; static I ODDP_X=0;            // бит x <=> 2x+1 простое
static inline bool oddPrime(I v){ if(v<3||!(v&1)||v>ODDP_X) return false; I x=v>>1; return (ODDP[x>>6]>>(x&63))&1; }
static void buildOddPrimes(I Xr){
  if(ODDP_X>=Xr) return; I n=(Xr>>1)+1; ODDP.assign((n>>6)+2,~0ULL); ODDP[0]&=~1ULL; // 1 не простое
  for(I x=1; ; x++){ I p=2*x+1; if(p*p>Xr) break; if(!((ODDP[x>>6]>>(x&63))&1)) continue; for(I y=(p*p)>>1; y<n; y+=p) ODDP[y>>6]&=~(1ULL<<(y&63)); }
  ODDP_X=Xr; }
struct CensusStats{ I pairs=0, feasible=0, words=0, tested=0, euler=0; };
static CensusStats runCensus(int Lr, I Xr, int TH, I vmin, I lower, I B0, I B1, bool print){
  const int M=105; int k=Lr-1; if(TH<=0) TH=max(1u,thread::hardware_concurrency());
  auto t0=chrono::steady_clock::now();
  buildOddPrimes(Xr);
  I A=(Xr-vmin)/((I)(k/2)*(k-k/2)), Bm=(Xr-vmin)/k; if(B1<0||B1>Bm) B1=Bm; if(B0<1) B0=1;
  I N=Xr/(128*M)+4, S=N+3;
  vector<uint64_t> bits((size_t)M*S,0);
  for(I v=3; v<=Xr; v+=2) if(oddPrime(v)){ I x=v>>1; I r=x%M, j=x/M; bits[r*S+1+(j>>6)]|=1ULL<<(j&63); }
  vector<int> wp, ps; for(int p=3;2*p<=Lr;p+=2){ bool pr=true; for(int q=3;q*q<=p;q+=2) if(p%q==0) pr=false; if(!pr) continue; if(M%p==0) wp.push_back(p); else ps.push_back(p); }
  vector<vector<unsigned char>> allowed((size_t)M*M);
  for(int a=0;a<M;a++) for(int B=0;B<M;B++){ bool good[M]; fill(good,good+M,true);
    for(int p:wp){ bool ok[8]; fill(ok,ok+p,true); for(int n=0;n<p;n++){ int q=(int)((((I)a*n*(n-k)+(I)B*n)%p+p)%p); ok[(p-q)%p]=false; }
      for(int r=0;r<M;r++) if(!ok[(2*r+1)%p]) good[r]=false; }
    for(int r=0;r<M;r++) if(good[r]) allowed[(size_t)a*M+B].push_back((unsigned char)r); }
  vector<int> ii{0}; for(int j:{(k-1)/2,k/4,1,k/7}) if(j>0 && 2*j<k && find(ii.begin(),ii.end(),j)==ii.end()) ii.push_back(j);
  int J=(int)ii.size(); vector<int> rest; for(int i=0;i<Lr;i++) if(find(ii.begin(),ii.end(),i)==ii.end() && find(ii.begin(),ii.end(),k-i)==ii.end()) rest.push_back(i);
  vector<I> blist; for(I B=B0;B<=B1;B++) if(!((k&1) && (B&1))) blist.push_back(B);
  atomic<size_t> nxt{0}; vector<CensusStats> st(TH); mutex wm; vector<thread> pool;
  for(int th=0;th<TH;th++) pool.emplace_back([&,th]{ CensusStats& s=st[th];
    vector<vector<uint64_t>> masks(J, vector<uint64_t>((size_t)M*S,0)); vector<Win> loc;
    for(size_t bi;(bi=nxt++)<blist.size();){ I B=blist[bi];
      for(int j=0;j<J;j++){ I delta=(I)(k-2*ii[j])*B/2; I d=delta/M, dr=delta%M; auto& m=masks[j];
        for(int r=0;r<M;r++){ I r2=r+dr, dd=d; if(r2>=M){ r2-=M; dd++; } I w=dd>>6; int sh=(int)(dd&63);
          const uint64_t* src=bits.data()+r2*S+1; const uint64_t* src0=bits.data()+(I)r*S+1; uint64_t* dest=m.data()+(I)r*S+1;
          for(I x=0;x<N;x++){ uint64_t z=0; if(x+w<N){ z=src[x+w]>>sh; if(sh) z|=src[x+w+1]<<(64-sh); } dest[x]=src0[x]&z; } } }
      for(I a=-A;a<=A;a++){ if(!a || ((a*(k-1)+B)&1)) continue; s.pairs++;
        const auto& ar=allowed[(size_t)(((a%M)+M)%M)*M+(size_t)(B%M)]; if(ar.empty()) continue;
        if(B%a==0 && llabs(B/a)<=k-1) continue;
        bool ok=true; for(int p:ps) if(a%p==0 && B%p){ ok=false; break; } if(!ok) continue;
        I b=B-a*k; auto Q=[&](I i){ return a*i*i+b*i; };
        I mn=0, mx=(I)k*B; I v=-b/(2*a); if(v<0) v=0; if(v>k) v=k;
        for(I z=max<I>(0,v-1); z<=min<I>(k,v+1); z++){ I q=Q(z); mn=min(mn,q); mx=max(mx,q); }
        if(mx-mn>Xr-vmin) continue;
        I lo=max(vmin-mn, lower-mx), hi=Xr-mx; if(!(lo&1)) lo++; if(!(hi&1)) hi--; if(lo>hi) continue; s.feasible++;
        I kl=lo>>1, kh=hi>>1; I rem[8], quo[8];
        for(int j=1;j<J;j++){ I off=Q(ii[j])/2; rem[j]=((off%M)+M)%M; quo[j]=(off-rem[j])/M; }
        I q[128]; bool qready=false;
        for(unsigned char r:ar){ if(kh<r) continue; I jlo=max<I>(0,(kl-r+M-1)/M), jhi=(kh-r)/M; if(jlo>jhi) continue;
          I wl=jlo>>6, wh=jhi>>6; const uint64_t* ptr[8]; I ww[8]; int rr[8];
          ptr[0]=masks[0].data()+(I)r*S+1;
          for(int j=1;j<J;j++){ I r2=r+rem[j], d=quo[j]; if(r2>=M){ r2-=M; d++; } rr[j]=(int)(((d%64)+64)%64); ww[j]=(d-rr[j])/64; ptr[j]=masks[j].data()+r2*S+1; }
          for(I w=wl; w<=wh; w++){ s.words++; uint64_t m=ptr[0][w];
            if(w==wl) m&=~0ULL<<(jlo&63); if(w==wh) m&=~0ULL>>(63-(jhi&63));
            for(int j=1;j<J && m;j++){ I vv=w+ww[j]; int sh=rr[j]; uint64_t z=ptr[j][vv]>>sh; if(sh) z|=ptr[j][vv+1]<<(64-sh); m&=z; }
            while(m){ int bit=__builtin_ctzll(m); m&=m-1; I x=((w<<6)+bit)*M+r; I c=2*x+1; s.tested++;
              if(!qready){ for(int i:rest) q[i]=Q(i); qready=true; }
              bool pass=true; for(int i:rest) if(!oddPrime(c+q[i])){ pass=false; break; } if(!pass) continue;
              I D=b*b-4*a*c; if(isEulerD(D)){ s.euler++; continue; }
              loc.push_back({a,b,c,D,c+mn,c+mx}); } } } } }
    lock_guard<mutex> g(wm); WINS.insert(WINS.end(),loc.begin(),loc.end()); });
  for(auto& t:pool) t.join();
  CensusStats S2; for(auto& v:st){ S2.pairs+=v.pairs; S2.feasible+=v.feasible; S2.words+=v.words; S2.tested+=v.tested; S2.euler+=v.euler; }
  double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
  if(print){ sort(WINS.begin(),WINS.end(),[](const Win&x,const Win&y){ return tie(x.mx,x.a,x.b,x.c)<tie(y.mx,y.a,y.b,y.c); });
    for(auto& w:WINS) printf("win L=%d D=%lld a=%lld b=%lld c=%lld n=0..%d min=%lld max=%lld\n",Lr,w.D,w.a,w.b,w.c,k,w.mn,w.mx);
    printf("CENSUS_STATS L=%d X=%lld vmin=%lld lower=%lld B=%lld..%lld pairs=%lld feasible=%lld words=%lld candidates=%lld euler=%lld windows=%llu seconds=%.2f\n",
      Lr,Xr,vmin,lower,B0,B1,S2.pairs,S2.feasible,S2.words,S2.tested,S2.euler,(unsigned long long)WINS.size(),el); fflush(stdout); }
  return S2;
}

// ============================ режим compare: две независимые программы на одной области ============================
// search (перебор по дискриминантам) и census (перебор по окнам) должны дать одно и то же множество окон длины L
// со значениями в (T, X]. Сравниваются наборы значений вместе с D.
static int runCompare(int Lr, I Xr, I Tr, int TH){
  if(Tr<0) Tr=2*Lr+1; QUIET=true;
  RUNS.clear(); SearchOpt o; o.L=Lr; o.X=Xr; o.T=Tr; o.threads=TH; o.progress=1; auto t0=chrono::steady_clock::now(); runSearch(o);
  double t1=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
  set<vector<I>> A,B;
  for(auto& r:RUNS){ for(I st=r.cs; st+Lr-1<=r.ce; st++){ vector<I> v; v.push_back(r.D); vector<I> vals; for(I n=st;n<st+Lr;n++) vals.push_back(fv(r.a,r.b,r.c,n)); sort(vals.begin(),vals.end()); v.insert(v.end(),vals.begin(),vals.end()); A.insert(v); } }
  WINS.clear(); auto t2=chrono::steady_clock::now(); runCensus(Lr,Xr,TH,Tr+1,3,1,-1,false);
  double t3=chrono::duration<double>(chrono::steady_clock::now()-t2).count();
  for(auto& w:WINS){ vector<I> v; v.push_back(w.D); vector<I> vals; for(I n=0;n<Lr;n++) vals.push_back(fv(w.a,w.b,w.c,n)); sort(vals.begin(),vals.end()); v.insert(v.end(),vals.begin(),vals.end()); B.insert(v); }
  QUIET=false; size_t onlyA=0, onlyB=0; for(auto& v:A) if(!B.count(v)) onlyA++; for(auto& v:B) if(!A.count(v)) onlyB++;
  printf("COMPARE L=%d X=%lld T=%lld: search windows=%llu (%.1f s), census windows=%llu (%.1f s), only in search=%llu, only in census=%llu -> %s\n",
    Lr,Xr,Tr,(unsigned long long)A.size(),t1,(unsigned long long)B.size(),t3,(unsigned long long)onlyA,(unsigned long long)onlyB,(onlyA==0&&onlyB==0)?"MATCH":"MISMATCH");
  int shown=0; for(auto& v:A) if(!B.count(v) && shown++<5){ printf("  only search: D=%lld min=%lld max=%lld\n",v[0],v[1],v.back()); }
  shown=0; for(auto& v:B) if(!A.count(v) && shown++<5){ printf("  only census: D=%lld min=%lld max=%lld\n",v[0],v[1],v.back()); }
  return (onlyA==0&&onlyB==0)?0:1;
}


// ============================ режим deep: глубокий поиск по лучшим дискриминантам ============================
// Фаза 1: просмотреть все допустимые D с dmin < |D| <= dmax и оставить K лучших по прогнозу (оконной оценке).
// Фаза 2: для каждого из них найти ВСЕ блоки длины >= L со значениями в (T, X], где X может быть очень большим
// (стоимость одного D растёт примерно линейно по X). Полнота — по каждому выбранному D; выбор D — эвристика.
static int runDeep(int Lr, I Xr, I Tr, int TH, bool neg, bool pos, I dmin, I dmax, I K, const string& listfile){
  if(TH<=0) TH=max(1u,thread::hardware_concurrency()); if(Tr<0) Tr=2*Lr+1;
  initTables(Lr,Xr,Tr,400);
  auto t0=chrono::steady_clock::now();
  I M=4; vector<I> wh{0,1};
  for(int p:{3,5,7,11,13,17,19}){ if(p>L) break; vector<I> nw; for(I j=0;j<p;j++) for(I r:wh){ I t=r+j*M; int rr=(int)(t%p); if(rr==0||sqrtp(rr,p)<0) nw.push_back(t);} M*=p; wh.swap(nw); }
  sort(wh.begin(),wh.end());
  I startB = neg ? -((dmax/M)+1)*M : ((dmin/M))*M; I endB = pos ? dmax : 0;
  atomic<I> nxt{startB}; vector<vector<pair<double,I>>> heaps(TH); atomic<I> scanned{0};
  fprintf(stderr,"deep phase 1: L=%d dmin=%lld dmax=%lld sign=%s K=%lld threads=%d\n",Lr,dmin,dmax,neg&&pos?"both":(neg?"neg":"pos"),K,TH);
  vector<thread> pool;
  for(int t=0;t<TH;t++) pool.emplace_back([&,t]{ auto& h=heaps[t]; auto cmp=[](const pair<double,I>& x,const pair<double,I>& y){ return x.first>y.first; }; I cnt=0;
    for(I base;(base=nxt.fetch_add(M))<=endB;){
      for(I r:wh){ I D=base+r; if(D==0) continue; I A=D<0?-D:D; if(A<=dmin||A>dmax) continue; if(D<0&&!neg) continue; if(D>0&&!pos) continue;
        if(D&1){ if(md(D,8)!=5) continue; }
        bool ok=true; for(size_t k=8;k<smallp.size();k++){ if(chi(D,smallp[k])==1){ok=false;break;} } if(!ok) continue;
        if(isEulerD(D)||isSquare(D)) continue; cnt++;
        double sc=keyD(D);
        if((I)h.size()<K){ h.push_back({sc,D}); push_heap(h.begin(),h.end(),cmp); }
        else if(sc>h.front().first){ pop_heap(h.begin(),h.end(),cmp); h.back()={sc,D}; push_heap(h.begin(),h.end(),cmp); } } }
    scanned+=cnt; });
  for(auto& th:pool) th.join(); pool.clear();
  vector<pair<double,I>> all; for(auto& h:heaps) all.insert(all.end(),h.begin(),h.end());
  sort(all.begin(),all.end(),[](auto& x,auto& y){ return x.first>y.first; }); if((I)all.size()>K) all.resize(K);
  double el1=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
  fprintf(stderr,"deep phase 1 done: admissible D=%lld, selected %llu, score range %.4f .. %.4f, %.0f s\n",(long long)scanned.load(),(unsigned long long)all.size(),all.empty()?0:all.back().first,all.empty()?0:all.front().first,el1);
  if(!listfile.empty()){ FILE* f=fopen(listfile.c_str(),"w"); if(f){ for(auto& x:all) fprintf(f,"%lld %.6f\n",x.second,x.first); fclose(f); } }
  // фаза 2
  atomic<size_t> nx2{0}; vector<Stats> stt(TH); atomic<size_t> done{0}; auto t1=chrono::steady_clock::now();
  fprintf(stderr,"deep phase 2: all blocks L>=%d with values in (%lld, %lld] for the %llu selected D\n",Lr,Tr,Xr,(unsigned long long)all.size());
  for(int t=0;t<TH;t++) pool.emplace_back([&,t]{ for(size_t i;(i=nx2++)<all.size();){ processD(all[i].second,stt[t]); size_t d=++done;
      if(!QUIET && d%max<size_t>(1,all.size()/40)==0){ double el=chrono::duration<double>(chrono::steady_clock::now()-t1).count(); fprintf(stderr,"progress %.1f%% %.0fs\n",100.0*d/all.size(),el); } } });
  for(auto& th:pool) th.join();
  Stats S; for(auto& s:stt){ S.goodD+=s.goodD; S.du_pre+=s.du_pre; S.forms+=s.forms; S.runs+=s.runs; }
  double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
  printf("DEEP_STATS L=%d X=%lld T=%lld D-range=(%lld,%lld] sign=%s admissible_D=%lld selected_D=%llu score>=%.6f (D,u)=%lld forms=%lld runs=%lld seconds=%.2f\n",
    Lr,Xr,Tr,dmin,dmax,neg&&pos?"both":(neg?"neg":"pos"),(long long)scanned.load(),(unsigned long long)all.size(),all.empty()?0:all.back().first,S.du_pre,S.forms,S.runs,el);
  fflush(stdout); return 0;
}

// ============================ режим plan: порог ключа и диапазон |D| под бюджет (v8.1) ============================
// По выборке допустимых D (половина равномерно по |D|, половина равномерно по ln|D|, каждому весу — 1/плотность)
// оценивает число допустимых D, стоимость processD (замер на подвыборке, стратифицированной по знаку и score),
// стоимость просмотра колеса (замер), и для ряда бюджетов печатает лучший отбор по ключу (dhi, порог) и, для
// сравнения, лучший отбор только по score. Модель улова: шанс блока у D пропорционален exp(beta*key),
// т.е. exp(beta*score)*(r+E)^(-beta*G); beta = 0.8 по замерам L = 24..30. Это модель, а не гарантия.
struct PSmp{ double w, r, sc, key, cost; I D; };
static int runPlan(int Lr, I Xr, I Tr, int TH, double beta, I nsamp, I ntime, U seed, double budgetH){
  if(TH<=0) TH=max(1u,thread::hardware_concurrency()); if(Tr<0) Tr=2*Lr+1;
  if(RKEY_G<=0) RKEY_G=1.5;
  initTables(Lr,Xr,Tr,400);
  long double Lm=L-1; I DnegMax=(I)floorl(4.0L*X*X/(Lm*Lm))+1, DposMax=max<I>((I)floorl(16.0L*X*X/(Lm*Lm)*1.001L)+4*X*T/(I)(Lm*Lm)+1000, 4*Umax*X+Umax*Umax+1000);
  const double G=RKEY_G, E=RKEY_E, rscale=4.0*(double)X*(double)X/((double)(L-1)*(L-1));
  auto now=[](){ return chrono::steady_clock::now(); }; auto t0=now();
  fprintf(stderr,"plan: L=%d X=%lld T=%lld Umax=%lld DnegMax=%lld DposMax=%lld key = score - %g*ln(r+%g), beta=%g, threads=%d\n",L,(long long)X,(long long)T,(long long)Umax,(long long)DnegMax,(long long)DposMax,G,E,beta,TH);
  // 1) scan cost per admissible D: the wheel loop of runSearch (with the key) on windows of positive D
  I M=4; vector<I> wh{0,1};
  for(int p:{3,5,7,11,13,17,19}){ if(p>L) break; vector<I> nw; for(I j=0;j<p;j++) for(I r:wh){ I t=r+j*M; int rr=(int)(t%p); if(rr==0||sqrtp(rr,p)<0) nw.push_back(t);} M*=p; wh.swap(nw); }
  sort(wh.begin(),wh.end());
  I nbPer=max<I>(1,(I)(4000000/max<size_t>(1,wh.size())));
  vector<double> scanT(TH,0); vector<I> scanA(TH,0); vector<thread> pool; double sink=0; mutex mu;
  for(int t=0;t<TH;t++) pool.emplace_back([&,t]{ I B0=max<I>(0,(DposMax/(3*M))*M)+(I)t*nbPer*M; I cnt=0; double acc=0; auto a=chrono::steady_clock::now();
    for(I j=0;j<nbPer;j++){ I base=B0+j*M; for(I r:wh){ I D=base+r; if(D<=0) continue;
        if(D&1){ if(md(D,8)!=5) continue; }
        bool ok=true; for(size_t k=8;k<smallp.size();k++){ if(chi(D,smallp[k])==1){ok=false;break;} } if(!ok) continue;
        if(isEulerD(D)||isSquare(D)) continue; cnt++; acc+=keyD(D); } }
    scanT[t]=chrono::duration<double>(chrono::steady_clock::now()-a).count(); scanA[t]=cnt; lock_guard<mutex> g(mu); sink+=acc; });
  for(auto& th:pool) th.join(); pool.clear();
  double sT=0; I sA=0; for(int t=0;t<TH;t++){ sT+=scanT[t]; sA+=scanA[t]; } const double scanPer = sA? sT/sA : 0;   // thread-seconds per admissible D
  // 2) importance sample of admissible D
  vector<vector<PSmp>> part(TH); vector<double> drawsT(TH,0); I per=(nsamp+TH-1)/TH;
  for(int t=0;t<TH;t++) pool.emplace_back([&,t]{ mt19937_64 rng(seed+1000003ULL*(U)(t+1)); uniform_real_distribution<double> u01(0,1); auto& v=part[t]; double dr=0;
    while((I)v.size()<per){ if(v.empty() && dr>=2e7) break; dr++; int neg=(int)(rng()&1); double Mmax= neg? (double)DnegMax : (double)DposMax; double lr=log(Mmax/3.0);
      double m = (u01(rng)<0.5)? 3.0+u01(rng)*(Mmax-3.0) : 3.0*exp(u01(rng)*lr);
      I mi=(I)m; if(mi<3) mi=3; if(mi>(I)Mmax) mi=(I)Mmax; I D= neg? -mi : mi;
      if(!admissibleD(D)) continue;
      double q=0.5/(Mmax-3.0)+0.5/((double)mi*lr);
      PSmp s; s.D=D; s.w=2.0/q; s.r=rOf(D); s.sc=scoreD(D); s.key=s.sc-G*log(s.r+E); s.cost=0; v.push_back(s); }
    drawsT[t]=dr; });
  for(auto& th:pool) th.join(); pool.clear();
  vector<PSmp> S; double draws=0; for(int t=0;t<TH;t++){ S.insert(S.end(),part[t].begin(),part[t].end()); draws+=drawsT[t]; }
  if(S.empty()){ fprintf(stderr,"error: plan found no admissible D for these L, X, T; use a larger X\n"); return 1; }
  for(auto& s:S) s.w/=draws;                     // now sum of w over a set = estimated number of admissible D in it
  // 3) processD cost on a subsample stratified by sign, score and r (the cost of a D depends on r: for D<0 the
  //    range of |a| shrinks like sqrt(1-r)); within a cell the plain mean is used
  const double sedge[]={-1e9,-12,-8,-4,-2,0,2,4,6,1e9}; const int NB=9;
  const double redge[]={-1,1e-3,1e-2,0.1,0.3,0.6,0.85,1.0,1.5,2.5,1e9}; const int NRB=10;
  auto cell=[&](const PSmp& s){ int b=0; while(b<NB-1 && s.sc>=sedge[b+1]) b++; int c=0; while(c<NRB-1 && s.r>=redge[c+1]) c++; return ((s.D<0?0:1)*NB+b)*NRB+c; };
  vector<vector<size_t>> byCell(2*NB*NRB); for(size_t i=0;i<S.size();i++) byCell[cell(S[i])].push_back(i);
  int nonempty=0; for(auto& v:byCell) if(!v.empty()) nonempty++;
  vector<size_t> job; mt19937_64 rj(seed^0xABCDEF); I perCell=max<I>(3,ntime/max(1,nonempty));
  for(auto& v:byCell){ shuffle(v.begin(),v.end(),rj); for(size_t j=0;j<v.size() && (I)j<perCell;j++) job.push_back(v[j]); }
  vector<double> tcost(job.size(),0); atomic<size_t> nx{0};
  for(int t=0;t<TH;t++) pool.emplace_back([&]{ Stats st; for(size_t i;(i=nx++)<job.size();){ auto a=chrono::steady_clock::now(); processD(S[job[i]].D,st); tcost[i]=chrono::duration<double>(chrono::steady_clock::now()-a).count(); } });
  for(auto& th:pool) th.join(); pool.clear();
  vector<double> cs(2*NB*NRB,0); vector<int> cn(2*NB*NRB,0); for(size_t i=0;i<job.size();i++){ int c=cell(S[job[i]]); cs[c]+=tcost[i]; cn[c]++; }
  for(auto& s:S){ int c=cell(s); s.cost = cn[c]? cs[c]/cn[c] : 0; }
  // 4) totals
  double Nneg=0,Npos=0,Call=0,Mall=0, kmax=-1e300; for(auto& s:S){ (s.D<0?Nneg:Npos)+=s.w; Call+=s.w*s.cost; kmax=max(kmax,s.key); }
  auto mw=[&](const PSmp& s){ return exp(beta*(s.key-kmax)); };
  for(auto& s:S) Mall+=s.w*mw(s);
  double el=chrono::duration<double>(now()-t0).count();
  printf("PLAN L=%d X=%lld T=%lld  key = score - %g*ln(r+%g), r = |D|(L-1)^2/(4X^2);  yield model exp(%g*key)\n",L,(long long)X,(long long)T,G,E,beta);
  printf("  admissible D (estimated): neg %.4g, pos %.4g;  sample %zu D from %.4g draws;  timed %zu D;  %.0f s\n",Nneg,Npos,S.size(),draws,job.size(),el);
  printf("  this machine, per thread with %d threads busy: scan %.3g us per admissible D, processD mean %.3g ms per admissible D\n",TH,scanPer*1e6,Call/(Nneg+Npos)*1e3);
  printf("  full search (all D, both signs): %.4g thread-hours of processD\n",Call/3600);
  // 5) best rule for each budget: key rule vs score-only rule, both with the best |D| bound
  const double rmaxL[]={1e-5,3e-5,1e-4,3e-4,1e-3,3e-3,0.01,0.03,0.1,0.2,0.4,1,2,4.01}; const int NR=14;
  struct Pref{ vector<double> c,m,n; vector<double> thr; double scan; I dhi; double rmax; };
  auto build=[&](double rmax,bool byKey){ Pref P; P.rmax=rmax; P.dhi=(I)floor(rmax*rscale); vector<const PSmp*> v; double nadm=0;
    for(auto& s:S) if(s.r<=rmax){ v.push_back(&s); nadm+=s.w; }
    sort(v.begin(),v.end(),[&](const PSmp* a,const PSmp* b){ return byKey? a->key>b->key : a->sc>b->sc; });
    double c=0,m=0,n=0; for(auto p:v){ c+=p->w*p->cost; m+=p->w*mw(*p); n+=p->w; P.c.push_back(c); P.m.push_back(m/Mall); P.n.push_back(n); P.thr.push_back(byKey?p->key:p->sc); }
    P.scan=nadm*scanPer; return P; };
  vector<Pref> PK, PS; for(int i=0;i<NR;i++){ PK.push_back(build(rmaxL[i],true)); PS.push_back(build(rmaxL[i],false)); }
  struct Best{ double y=0, thr=0, n=0, rmax=0, scan=0; I dhi=0; };
  auto best=[&](const vector<Pref>& PP,double B){ Best b; for(auto& P:PP){ if(P.scan>=B || P.c.empty()) continue;
      size_t j=upper_bound(P.c.begin(),P.c.end(),B-P.scan)-P.c.begin(); if(j==0) continue; j--;
      if(P.m[j]>b.y){ b.y=P.m[j]; b.thr=P.thr[j]; b.n=P.n[j]; b.rmax=P.rmax; b.dhi=P.dhi; b.scan=P.scan; } } return b; };
  printf("\n  budget       | key rule: yield  r_max   --dhi       --score(key)  selected D  scan share | score only: yield  r_max  --score | gain\n");
  printf("  thread-hours |                                                                           |                                  |\n");
  vector<double> budgets; for(double f:{1e-5,3e-5,1e-4,3e-4,1e-3,3e-3,1e-2,3e-2,1e-1}) budgets.push_back(f*Call);
  if(budgetH>0){ budgets.push_back(budgetH*3600); sort(budgets.begin(),budgets.end()); }
  for(double B:budgets){ Best k=best(PK,B), s=best(PS,B); if(k.y<=0) continue;
    printf("  %12.4g | %6.1f%%  %6.3g  %-11lld %10.4f  %10.4g  %5.1f%%     | %6.1f%%  %6.3g  %8.4f | x%.2f%s\n",B/3600,100*k.y,k.rmax,(long long)k.dhi,k.thr,k.n,100*k.scan/B,100*s.y,s.rmax,s.thr,s.y>0?k.y/s.y:0.0,(budgetH>0&&fabs(B-budgetH*3600)<1e-9*B)?"  <- --budget":""); }
  printf("\n  yield = model share of ALL blocks of length >= L with values in (T,X] (all D); it is a heuristic estimate.\n");
  printf("  run a row as:  qgen top --L %d --X %lld --rkey %.17g",L,(long long)X,G);
  if(E!=0.001) printf(" --reps %.17g",E);
  if(T!=2*L+1) printf(" --T %lld",(long long)T);
  printf(" --score <key threshold> --dhi <dhi>  (split --dlo/--dhi into portions)\n");
  fflush(stdout); (void)sink; return 0;
}

// ============================ selftest ============================
static int runSelftest(int TH){
  printf("qgen v8.1 selftest\n"); fflush(stdout);
  QUIET=true; int fails=0; auto t0=chrono::steady_clock::now();
  auto say=[&](const char* name,bool ok,const string& extra){ printf("[%s] %s %s\n",ok?"PASS":"FAIL",name,extra.c_str()); fflush(stdout); if(!ok) fails++; };
  { RUNS.clear(); SearchOpt o; o.L=16; o.X=10000; o.T=33; o.threads=TH; runSearch(o);
    say("search L=16 X=1e4 T=33: 614 blocks (matches brute force bf)", RUNS.size()==614, "got "+to_string(RUNS.size())); }
  { RUNS.clear(); SearchOpt o; o.L=34; o.X=300000; o.threads=TH; runSearch(o);
    auto has=[&](I D,I a,int len){ for(auto& r:RUNS) if(r.D==D&&r.a==a&&r.core==len) return true; return false; };
    bool ok=RUNS.size()==5 && has(-991027,193,37) && has(-222643,43,35) && has(-424708,514,34) && has(8103597,-3,34);
    say("search L=34 X=3e5: blocks 37,35,34,34 (+mirror)", ok, "got "+to_string(RUNS.size())+" runs"); }
  { RUNS.clear(); size_t n=runAnchor(22,20000,TH,45); int ne=0; for(auto& r:RUNS) if(!isEulerD(r.D)) ne++;
    say("anchor L=22 X=2e4 T=45: 27 runs, 17 non-Euler", n==27&&ne==17, "got "+to_string(n)+"/"+to_string(ne)); }
  { RUNS.clear(); SearchOpt o; o.L=34; o.X=300000; o.threads=TH; o.targeted=true; o.topPct=5; o.sample=20000; runSearch(o);
    bool has37=false; for(auto& r:RUNS) if(r.D==-991027) has37=true;
    say("top 5% L=34 X=3e5: finds the 37-block", has37, "got "+to_string(RUNS.size())+" runs"); }
  { RUNS.clear(); SearchOpt o; o.L=34; o.X=300000; o.threads=TH; o.targeted=true; o.topPct=1; double g0=RKEY_G, e0=RKEY_E; RKEY_G=1.5; RKEY_E=1e-3; runSearch(o); RKEY_G=g0; RKEY_E=e0;
    say("top 1% --rkey 1.5 L=34 X=3e5: all 5 runs of the full search (plain top 1% finds 4)", RUNS.size()==5, "got "+to_string(RUNS.size())+" runs"); }
  { RUNS.clear(); SearchOpt o; o.L=8; o.X=3000; o.threads=TH; runSearch(o);
    say("search L=8 X=3000: 19032 blocks (matches brute force bf; discrete geometry of D>0)", RUNS.size()==19032, "got "+to_string(RUNS.size())); }
  { int L37=0; for(I n=-20;n<=16;n++) if(isprime64((U)fv(193,75,1291,n))) L37++; say("check 193n^2+75n+1291: 37 primes", L37==37, ""); }
  { WINS.clear(); runCensus(37,100000,TH,3,3,1,-1,false); bool ok=WINS.size()==1 && WINS[0].mx==76991 && WINS[0].a==193;
    say("census L=37 X=1e5: one window, height 76991 = H(37)", ok, "got "+to_string(WINS.size())); }
  { QUIET=true; int rc=runCompare(16,10000,33,TH); QUIET=true; say("compare L=16 X=1e4: search and census agree", rc==0, ""); }
  { QUIET=true; int rc=runCompare(8,3000,17,TH); QUIET=true; say("compare L=8 X=3000: search and census agree", rc==0, ""); }
  { int L39=0; for(I n=-27;n<=11;n++) if(isprime64((U)fv(32502,27120,1048129,n))) L39++; say("check 32502n^2+27120n+1048129: 39 primes (record of 28.11.2026)", L39==39, ""); }
  QUIET=false; double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
  printf("selftest: %s (%d failed), %.1f s\n",fails?"FAILED":"all passed",fails,el); return fails?1:0;
}

// ============================ справка и разбор аргументов ============================
static void help(){
  puts(
"qgen — поиск квадратичных многочленов с длинными блоками различных положительных простых\n"
"\n"
"ИСПОЛЬЗОВАНИЕ\n"
"  qgen <режим> [параметры]\n"
"\n"
"РЕЖИМЫ\n"
"  search    Все блоки длины >= L, все значения в (T, X].        Строго и полно.\n"
"  anchor    Все блоки длины >= L со значениями <= X, содержащие\n"
"            хотя бы одно значение <= T.                          Строго и полно.\n"
"  all       search + anchor: ВСЕ блоки длины >= L со значениями <= X.\n"
"  top       Как search, но только лучшие P% дискриминантов по прогнозу.\n"
"            Эвристика: находит большинство блоков за малую долю времени,\n"
"            но НЕ доказывает отсутствие остальных.\n"
"  census    Перепись по высоте другим, независимым алгоритмом (ось B, битовые\n"
"            маски простых; идея ChatGPT): все окна длины L со значениями в\n"
"            [vmin, X] и наибольшим значением >= lower.            Строго и полно.\n"
"  compare   Запустить search и census на одной области и сверить множества\n"
"            окон: независимая проверка полноты обеих программ.\n"
"  deep      Глубокий поиск: из всех D с |D| в (dmin, dmax] выбрать K лучших по\n"
"            прогнозу и для каждого найти ВСЕ блоки до очень больших X.\n"
"            Полно для выбранных D; выбор D — эвристика. Для штурма L=41.\n"
"  plan      Подобрать порог ключа (--rkey) и границу |D| под бюджет: оценка по\n"
"            выборке D и замерам времени на этой машине; сравнение с отбором\n"
"            только по score. Эвристика (модель улова), не гарантия.\n"
"  check a b c   Проверить многочлен a n^2 + b n + c (самые длинные блоки).\n"
"  info D        Локальная структура дискриминанта D и его прогноз.\n"
"  selftest      Встроенные регрессионные тесты (~10-30 с).\n"
"  help          Эта справка.\n"
"\n"
"ПАРАМЕТРЫ (search, anchor, all, top)\n"
"  --L N          минимальная длина блока (8..60)                  [обязательно]\n"
"  --X N          граница значений                                  [обязательно]\n"
"  --threads N    число потоков (по умолчанию: все ядра)\n"
"  --T N          порог малых значений, по умолчанию 2L+1\n"
"  --sign S       both | neg | pos  — знак дискриминанта (search/top), по умолчанию both\n"
"  --dlo N --dhi N   только lo < |D| <= hi (порции для долгих прогонов)\n"
"  --progress N   сколько строк прогресса печатать (по умолчанию 40)\n"
"ПАРАМЕТРЫ режима top\n"
"  --top P        доля в процентах (по умолчанию 5): лучших D при --rank delta,\n"
"                 всех форм при --rank pair\n"
"  --rank R       delta (по умолчанию): прогноз по дискриминанту D;\n"
"                 pair: двухступенчатый прогноз по паре (D, a) — точнее на форму,\n"
"                 но с большими постоянными расходами (выгоден при больших X)\n"
"  --pre Q        rank=pair: сначала оставить Q% лучших D (по умолчанию 5*P)\n"
"  --dscore S     rank=pair: явный порог отсева по D (вместе с --score — для порций)\n"
"  --score S      явный порог прогноза (вместо --top; нужен для порций,\n"
"                 чтобы все порции использовали один и тот же порог)\n"
"  --sample N     размер выборки для оценки порога (по умолчанию 100000)\n"
"  --score-max S  обработать только D с прогнозом < S (полоса между двумя порогами:\n"
"                 например, добрать 1-3%, не повторяя уже пройденный 1%)\n"
"  --pscore N     простые до N в прогнозе (по умолчанию 400)\n"
"  --seed N       зерно выборки (по умолчанию 12345)\n"
"  --control P    rank=delta: дополнительно обработать случайные P% НЕотобранных D\n"
"                 (находки помечаются ctrl=1) — честный контроль эффективности отбора\n"
"  --rkey G       v8.1: отбор по ключу key = score - G*ln(r + E), r = |D|(L-1)^2/(4X^2):\n"
"                 малые |D| получают надбавку. --score/--top тогда относятся к ключу.\n"
"                 Рекомендуется G = 1.5 (замеры L = 24..30); 0 = выключено (как v8).\n"
"                 Действует также в deep (выбор K лучших D) и в info.\n"
"  --reps E       E в ключе (по умолчанию 0.001)\n"
"ПАРАМЕТРЫ plan\n"
"  --L N --X N [--rkey G] [--reps E] [--beta B] [--sample N] [--ntime N] [--threads N]\n"
"                 beta: крутизна модели улова (0.8); sample: размер выборки D (200000);\n"
"                 ntime: сколько D замерить processD (3000);\n"
"  --budget H     добавить строку для бюджета H потоко-часов этой машины\n"
"ПАРАМЕТРЫ census\n"
"  --L N --X N    длина окна и граница значений (X до 1e9; память около X/8 байт)\n"
"  --vmin N       наименьшее допустимое значение (по умолчанию 3)\n"
"  --lower N      только окна с наибольшим значением >= N (полосы по высоте)\n"
"  --bmin/--bmax  диапазон оси B = f(k)-f(0) (порции для долгих прогонов)\n"
"ПАРАМЕТРЫ deep\n"
"  --L N --X N    длина и граница значений (X до ~1e10)\n"
"  --dmax N [--dmin N]   диапазон |D| для отбора; --K N  сколько лучших D (по умолчанию 10000)\n"
"  --list FILE    сохранить выбранные D и их оценки; --sign both|neg|pos\n"
"ПАРАМЕТРЫ compare\n"
"  --L N --X N [--T N]   сравнить окна со значениями в (T, X], T по умолчанию 2L+1\n"
"ПАРАМЕТРЫ check / info\n"
"  --range N      check: искать в n = -N..N (по умолчанию 10000)\n"
"  --L N          info: длина, для которой считать допустимость и прогноз (по умолчанию 38)\n"
"\n"
"ВЫВОД\n"
"  stdout: строки 'run ...' / 'anchor run ...' и итоговая строка STATS / ANCHOR_STATS\n"
"  stderr: параметры, порог прогноза, прогресс\n"
"\n"
"ПРИМЕРЫ\n"
"  qgen selftest\n"
"  qgen all --L 38 --X 10000000 --threads 8 > res.txt 2> log.txt\n"
"  qgen search --L 38 --X 10000000 --threads 8 --sign neg --dlo 0 --dhi 100000000000\n"
"  qgen top --L 38 --X 40000000 --top 1 --threads 8\n"
"  qgen top --L 38 --X 40000000 --score 12.345 --dlo 0 --dhi 500000000000\n"
"  qgen census --L 37 --X 100000          (находит H(37) = 76991)\n"
"  qgen compare --L 30 --X 300000\n"
"  qgen top --L 38 --X 40000000 --top 1 --control 0.2\n"
"  qgen deep --L 41 --X 1000000000 --dmax 2000000000000 --K 100000 --threads 8\n"
"  qgen plan --L 41 --X 600000000 --rkey 1.5 --threads 8\n"
"  qgen top --L 41 --X 600000000 --rkey 1.5 --score 9.87 --dlo 0 --dhi 1000000000000\n"
"  qgen check 193 75 1291\n"
"  qgen info -991027 --L 38 --X 254119\n"
"\n"
"Старый вызов  qgen L X threads [T] [both|neg|pos] [Dlo Dhi]  работает как search.");
}

static bool isNum(const char* s){ if(*s=='-'||*s=='+') s++; if(!*s) return false; for(;*s;s++) if(!isdigit((unsigned char)*s)) return false; return true; }

int main(int argc,char**argv){
#ifdef _WIN32
  SetConsoleOutputCP(65001);
#endif
  setvbuf(stderr,nullptr,_IONBF,0);
  if(argc<2){ help(); return 0; }
  string mode=argv[1];
  if(mode=="help"||mode=="-h"||mode=="--help"||mode=="/?"){ help(); return 0; }
  if(mode=="version"||mode=="--version"){ puts("qgen v8.1"); return 0; }
  // старый позиционный вызов
  if(isNum(argv[1])){
    if(argc<4){ help(); return 1; }
    SearchOpt o; o.L=atoi(argv[1]); o.X=atoll(argv[2]); o.threads=atoi(argv[3]); if(argc>4) o.T=atoll(argv[4]);
    if(argc>5){ string s=argv[5]; o.neg=s!="pos"; o.pos=s!="neg"; } if(argc>7){ o.dlo=atoll(argv[6]); o.dhi=atoll(argv[7]); }
    if(o.L<8||o.L>60||o.X<=2*o.L+1){ fprintf(stderr,"bad params\n"); return 1; }
    runSearch(o); return 0; }
  // разбор --ключ значение и позиционных аргументов
  map<string,string> kv; vector<string> pos;
  for(int i=2;i<argc;i++){ string a=argv[i];
    if(a.size()>2 && a[0]=='-' && a[1]=='-'){ string k=a.substr(2); if(i+1>=argc){ fprintf(stderr,"missing value for %s\n",a.c_str()); return 1; } kv[k]=argv[++i]; }
    else pos.push_back(a); }
  auto gi=[&](const string& k,I d){ return kv.count(k)?atoll(kv[k].c_str()):d; };
  auto gd=[&](const string& k,double d){ return kv.count(k)?atof(kv[k].c_str()):d; };
  const set<string> known={"L","X","threads","T","sign","dlo","dhi","progress","top","score","sample","pscore","seed","range","rank","dscore","pre","control","vmin","lower","bmin","bmax","K","dmin","dmax","list","score-max","rkey","reps","beta","ntime","budget"};
  if(kv.count("rkey")){ RKEY_G=gd("rkey",0); if(!(RKEY_G>=0&&RKEY_G<=20)){ fprintf(stderr,"--rkey must be in [0,20]\n"); return 1; } }
  if(kv.count("reps")){ RKEY_E=gd("reps",1e-3); if(!(RKEY_E>0&&RKEY_E<=1)){ fprintf(stderr,"--reps must be in (0,1]\n"); return 1; } }
  for(auto& [k,v]:kv) if(!known.count(k)){ fprintf(stderr,"unknown option --%s (see: qgen help)\n",k.c_str()); return 1; }

  if(mode=="selftest") return runSelftest((int)gi("threads",0));
  if(mode=="census"){ int Lr=(int)gi("L",0); I Xr=gi("X",0); if(Lr<4||Lr>120||Xr<10||Xr>1000000000LL){ fprintf(stderr,"census: need --L 4..120 and --X up to 1e9 (see: qgen help)\n"); return 1; }
    I vmin=gi("vmin",3); if(vmin<3) vmin=3; runCensus(Lr,Xr,(int)gi("threads",0),vmin,gi("lower",3),gi("bmin",1),gi("bmax",-1),true); return 0; }
  if(mode=="deep"){ int Lr=(int)gi("L",0); I Xr=gi("X",0); if(Lr<8||Lr>60||Xr<=2*Lr+1){ fprintf(stderr,"deep: need --L 8..60 and --X (see: qgen help)\n"); return 1; }
    string sg=kv.count("sign")?kv["sign"]:"both"; bool ng=sg!="pos", ps2=sg!="neg"; I dmax=gi("dmax",0); if(dmax<=0){ fprintf(stderr,"deep: need --dmax (upper bound of |D| for phase 1)\n"); return 1; }
    return runDeep(Lr,Xr,gi("T",-1),(int)gi("threads",0),ng,ps2,gi("dmin",0),dmax,gi("K",10000),kv.count("list")?kv["list"]:string()); }
  if(mode=="plan"){ int Lr=(int)gi("L",0); I Xr=gi("X",0); if(Lr<8||Lr>60||Xr<=2*Lr+1){ fprintf(stderr,"plan: need --L 8..60 and --X (see: qgen help)\n"); return 1; }
    { I Tv=gi("T",-1); if(Tv>=0 && (Tv<Lr+1||Xr<=Tv)){ fprintf(stderr,"need T >= L+1 and X > T\n"); return 1; } }
    return runPlan(Lr,Xr,gi("T",-1),(int)gi("threads",0),gd("beta",0.8),gi("sample",200000),gi("ntime",3000),(U)gi("seed",12345),gd("budget",0)); }
  if(mode=="compare"){ int Lr=(int)gi("L",0); I Xr=gi("X",0); if(Lr<8||Lr>60||Xr<=2*Lr+1){ fprintf(stderr,"compare: need --L 8..60 and --X (see: qgen help)\n"); return 1; }
    return runCompare(Lr,Xr,gi("T",-1),(int)gi("threads",0)); }
  if(mode=="check"){ if(pos.size()<3){ fprintf(stderr,"usage: qgen check a b c [--range N]\n"); return 1; }
    return runCheck(atoll(pos[0].c_str()),atoll(pos[1].c_str()),atoll(pos[2].c_str()),gi("range",10000)); }
  if(mode=="info"){ if(pos.size()<1){ fprintf(stderr,"usage: qgen info D [--L N]\n"); return 1; }
    RKEY_G=gd("rkey",0); RKEY_E=gd("reps",1e-3);
    return runInfo(atoll(pos[0].c_str()),(int)gi("L",38),(int)gi("pscore",400),gi("X",0)); }
  if(mode=="search"||mode=="top"||mode=="anchor"||mode=="all"){
    SearchOpt o; o.L=(int)gi("L",0); o.X=gi("X",0); o.T=gi("T",-1); o.threads=(int)gi("threads",0);
    string s=kv.count("sign")?kv["sign"]:"both"; if(s!="both"&&s!="neg"&&s!="pos"){ fprintf(stderr,"--sign must be both|neg|pos\n"); return 1; }
    o.neg=s!="pos"; o.pos=s!="neg"; o.dlo=gi("dlo",0); o.dhi=gi("dhi",-1); o.progress=(int)gi("progress",40);
    o.targeted=(mode=="top"); CTRLP=gd("control",0); if(kv.count("score-max")) o.smax=gd("score-max",0); o.topPct=gd("top",5); if(kv.count("score")) o.thr=gd("score",0); if(kv.count("dscore")) o.dthr=gd("dscore",0); o.prePct=gd("pre",-1); o.sample=gi("sample",-1); { string rk=kv.count("rank")?kv["rank"]:"delta"; if(rk!="pair"&&rk!="delta"){ fprintf(stderr,"--rank must be pair|delta\n"); return 1; } o.rankPair=(rk=="pair"); } o.PS=(int)gi("pscore",400); o.seed=(U)gi("seed",12345);
    if(o.L<8||o.L>60){ fprintf(stderr,"--L must be in 8..60 (see: qgen help)\n"); return 1; }
    if(o.X<=0){ fprintf(stderr,"--X is required (see: qgen help)\n"); return 1; }
    I Tv=o.T<0?2*o.L+1:o.T; if(Tv<o.L+1||o.X<=Tv){ fprintf(stderr,"need T >= L+1 and X > T\n"); return 1; }
    if(o.targeted && (o.topPct<=0||o.topPct>100)){ fprintf(stderr,"--top must be in (0,100]\n"); return 1; }
    if(mode=="anchor"){ runAnchor(o.L,o.X,o.threads,o.T); return 0; }
    runSearch(o); if(mode=="all") runAnchor(o.L,o.X,o.threads,o.T); return 0; }
  fprintf(stderr,"unknown mode '%s' (see: qgen help)\n",mode.c_str()); return 1;
}
