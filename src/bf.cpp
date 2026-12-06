// bf.cpp — независимый грубый перебор для проверки qgen на малых X.
// Никаких теоретико-числовых фильтров: только перебор (a,b,c) в заведомо широких рамках,
// точные интервалы T<f(n)<=X через целый isqrt, решето Эратосфена до X, проверка различности.
// Печатает все максимальные блоки длины >= L.  usage: bf L X T margin
#include <bits/stdc++.h>
using namespace std; typedef long long I; typedef __int128 W;
I isq(I n){ if(n<0) return -1; I s=sqrtl((long double)n); while(s*s>n) s--; while((s+1)*(s+1)<=n) s++; return s; }
I fl(I a,I b){ return a>=0? a/b : -((-a+b-1)/b); } I ce(I a,I b){ return -fl(-a,b); }
int main(int argc,char**argv){
  if(argc<5 || string(argv[1])=="help" || string(argv[1])=="--help"){
    puts("bf - independent brute force for checking qgen on small X (no number-theoretic filters)\n"
         "usage: bf L X T margin\n"
         "  L      minimal block length\n  X      bound on values\n  T      only values > T count (use the same T as qgen, default 2L+1)\n"
         "  margin how much wider than the theoretical search region to look (1.1 .. 1.3)\n"
         "example: bf 16 10000 33 1.3   (compare with: qgen search --L 16 --X 10000 --T 33 -> 614 blocks)");
    return argc<5;
  }
  int L=atoi(argv[1]); I X=atoll(argv[2]), T=atoll(argv[3]); double mg=atof(argv[4]);
  vector<char> comp(X+1,0); comp[0]=comp[1]=1; for(I i=2;i*i<=X;i++) if(!comp[i]) for(I j=i*i;j<=X;j+=i) comp[j]=1;
  auto P=[&](I v){ return v>T && v<=X && !comp[v]; };
  double Lm=L-1; I Amax=(I)(mg*4.0*X/(Lm*Lm))+2; I Dneg=(I)(mg*4.0*X*X/(Lm*Lm)), Dpos=(I)(mg*mg*16.0*X*X/(Lm*Lm));
  long long forms=0; vector<string> out;
  for(I u=1;u<=Amax;u++) for(I b=0;b<=u;b++) for(int sg:{1,-1}){
    I a=sg*u; I clo,chi;
    if(sg>0){ clo=ce(b*b-Dpos,4*u); chi=fl(b*b+Dneg,4*u); } else { clo=fl(-b*b,4*u)+1; chi=fl(Dpos-b*b,4*u); }
    for(I c=clo;c<=chi;c++){
      I D=b*b-4*a*c; if(D==0) continue; if(D<0 && (-D)%163==0){ I t=(-D)/163, s=isq(t); if(s*s==t) continue; }
      forms++;
      auto f=[&](I n){ return a*n*n+b*n+c; };
      // integer ranges of y=2un+sg*b ... use: 4a f(n) = (2an+b)^2 - D
      vector<pair<I,I>> iv;
      if(sg>0){ I Q=4*u*X+D; if(Q<0) continue; I S=isq(Q); I Q2=4*u*T+D; // f>T  <=> (2un+b)^2 > Q2
        I lo=ce(-S-b,2*u), hi=fl(S-b,2*u); if(hi-lo+1<L) continue;
        if(Q2<0) iv.push_back({lo,hi}); else { I S2=isq(Q2); // exclude |2un+b|<=S2
          I mlo=ce(-S2-b,2*u), mhi=fl(S2-b,2*u); if(mlo>mhi) iv.push_back({lo,hi}); else { iv.push_back({lo,min(hi,mlo-1)}); iv.push_back({max(lo,mhi+1),hi}); } } }
      else { // a=-u: 4a f = (2an+b)^2 - D -> f>T <=> (2un-b)^2 < D-4uT
        I Q=D-4*u*T; if(Q<=0) continue; I S=isq(Q-1); I lo=ce(b-S,2*u), hi=fl(b+S,2*u); if(hi-lo+1<L) continue;
        I Q2=D-4*u*X; // f<=X <=> (2un-b)^2 >= Q2
        if(Q2<=0) iv.push_back({lo,hi}); else { I S2=isq(Q2-1); I mlo=ce(b-S2,2*u), mhi=fl(b+S2,2*u); if(mlo>mhi) iv.push_back({lo,hi}); else { iv.push_back({lo,min(hi,mlo-1)}); iv.push_back({max(lo,mhi+1),hi}); } } }
      vector<pair<I,I>> iv2; // split at the symmetry axis i+j=-b/a when it is an integer (elementary: f(i)=f(j) <=> i=j or i+j=-b/a)
      for(auto [lo,hi]:iv){ if(hi<lo) continue; if(b%u==0){ I k=-b/a; I h1=fl(k,2), h2=ce(k,2); iv2.push_back({lo,min(hi,h1)}); iv2.push_back({max(lo,h2),hi}); } else iv2.push_back({lo,hi}); }
      for(auto [lo,hi]:iv2){ if(hi-lo+1<L) continue;
        I n=lo; while(n<=hi){ if(!P(f(n))){ n++; continue; } I s=n; while(n<=hi && P(f(n))) n++;
          if(n-s>=L){ set<I> sv; for(I m=s;m<n;m++) sv.insert(f(m)); if((I)sv.size()!=n-s) { fprintf(stderr,"REPEAT?\n"); }
            char buf[200]; snprintf(buf,200,"run=%lld D=%lld a=%lld b=%lld c=%lld n=%lld..%lld",n-s,D,a,b,c,s,n-1); out.push_back(buf); } } }
    }
  }
  fprintf(stderr,"forms=%lld Amax=%lld\n",forms,Amax);
  sort(out.begin(),out.end()); for(auto&s:out) puts(s.c_str());
}
