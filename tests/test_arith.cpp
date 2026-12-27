// Unit tests for the modular arithmetic added in qgen v8, against definitions / brute force.
//   g++ -O2 -march=native -std=c++17 -pthread test_arith.cpp -o test_arith && ./test_arith
// 1. sqrtPP: all square roots of N modulo q^f, compared with exhaustive search over x < q^f,
//    for every N, for q = 2, 3, 5, 7, 11, 13 and q^f <= 2*10^5, and q = 101, 65537, 65539 (f = 1).
// 2. jacobi: equals the Euler criterion for 2*10^6 random primes below 4*10^9.
// 3. sqrtBig: on 3*10^5 random primes in (2^16, 2^26), returns a square root of r exactly when r is a residue.
#define main qgen_main
#include "../src/qgen.cpp"
#undef main
int main(){
  initTables(8,10000000LL,17,400);
  long bad=0, cases=0;
  for(I q: {2,3,5,7,11,13,101,65537,65539}){
    I m=1; for(int f=1;;f++){ m*=q; if(m>(q<100?200000:q)) break;
      vector<vector<I>> br(m); for(I x=0;x<m;x++) br[(I)mulm(x,x,m)].push_back(x);
      for(I N=0;N<m;N++){ vector<I> s; sqrtPP(N,q,f,m,s); sort(s.begin(),s.end()); cases++;
        if(s!=br[N]){ if(bad<5) printf("sqrtPP MISMATCH q=%lld f=%d N=%lld\n",q,f,N); bad++; } } } }
  printf("sqrtPP : %ld cases, %ld mismatches\n",cases,bad);
  mt19937_64 g(1); long jb=0;
  for(int i=0;i<2000000;i++){ U p; do{ p=(g()%4000000000ULL)|1; }while(!isprime64(p)); U a=g()%p; if(!a) continue;
    if((powm(a,(p-1)/2,p)==1?1:-1)!=jacobi(a,p)) jb++; }
  printf("jacobi : 2000000 cases, %ld mismatches\n",jb);
  long sb=0; for(int i=0;i<300000;i++){ U p; do{ p=65537+g()%((1u<<26)-65537); }while(!isprime64(p));
    U r=1+g()%(p-1); int y=sqrtBig(r,p); bool qr=powm(r,(p-1)/2,p)==1;
    if(qr){ if(y<0 || mulm((U)y,(U)y,p)!=r) sb++; } else if(y!=-1) sb++; }
  printf("sqrtBig: 300000 cases, %ld bad\n",sb);
  bool ok=!bad&&!jb&&!sb; puts(ok?"ALL ARITHMETIC TESTS PASSED":"FAILURES"); return ok?0:1;
}
