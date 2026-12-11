/* lib wdickman (moved unchanged from exp743 wd743.c, for exp 744): weighted-Dickman model, hybrid: exact sequential convolution of local factors for p <= P0, log-derivative recursion
   for P0 < p <= y. P(f(n) is n^a-smooth) = A * density at log f of prod_{p<=y} (sum_e w_p(e) delta_{e log p}),
   w_p(e) = P(v_p(f) = e)/P(v_p(f) = 0).  poly 0: integers of size n^2 (A = 1); 1: n^2+1; 3: n^2+n+1.
   poly 2 (added for exp 744): shifted primes p - 1 (or p + 1), size n, NLO..NHI a range of primes weighted by
   dn/ln n; P(q^e || p -+ 1) = q^-e for odd q (w_q(e) = q^-e (q-1)/(q-2)), 2-part with absolute weights 2^-e (e >= 1),
   A = 2 C_2 = 1.3203236316.
   polys 4, 5 (added for exp 745): cubics n^3 + 2 (field Q(2^(1/3)), A = 1.2985395576) and n^3 - 3n + 1 (cyclic,
   conductor 9, A = 2.9783198573); unramified p with r roots: P(v_p = e) = r (1 - 1/p) p^-e, so
   w_p(e) = r (1 - 1/p) p^-e/(1 - r/p) and c_e = p^-e + (-1)^(e+1) ((r-1)/(p-r))^e; ramified p = 2 (n^3+2) and
   p = 3 (both) have v_p = 1 with probability 1/p, else 0. A from exp 745's const745.py (Dedekind residue).
   usage: wdickman POLY NLO NHI NSUB delta P0 a1 a2 ...  (average over n in [NLO, NHI], NSUB subranges, y = n_mid^a,
   density averaged over the subrange's log f window with weight proportional to dn) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static int poly;
static long mpow(long b,long e,long m){ long r=1; b%=m; while(e){ if(e&1) r=(__int128)r*b%m; b=(__int128)b*b%m; e>>=1;} return r; }
/* root count mod p of the cubic (unramified p) */
static int rcub(long p){
  if(poly==4){ if(p%3==2) return 1; return mpow(2,(p-1)/3,p)==1?3:0; }
  return (p%9==1||p%9==8)?3:0;
}
/* local weights w_p(e) for e = 0..; returns 0 if p never divides */
static double wloc(long p,int e){
  if(e==0) return 1;
  if(poly>=4){ if((poly==4&&p==2)||p==3) return e==1?1.0/(p-1):0; int r=rcub(p); if(!r) return 0; return r*(1-1.0/p)/(1-(double)r/p)*pow(p,-e); }
  if(poly==0) return pow(p,-e);
  if(poly==1){ if(p==2) return e==1?1:0; if(p%4!=1) return 0; return 2*(1-1.0/p)/(1-2.0/p)*pow(p,-e); }
  if(poly==2){ if(p==2) return pow(2,-e); return (p-1.0)/(p-2.0)*pow(p,-e); }
  if(p==3) return e==1?0.5:0; if(p%3!=1) return 0; return 2*(1-1.0/p)/(1-2.0/p)*pow(p,-e);
}
/* log-derivative coefficient c_e (lambda(p^e) = c_e log p) */
static double cloc(long p,int e){
  if(poly>=4&&((poly==4&&p==2)||p==3)) return ((e%2)?1:-1)*pow(p-1.0,-e); /* ramified: factor 1 + x/(p-1) */
  if(poly>=4){ int r=rcub(p); if(!r) return 0; return pow(p,-e)+((e%2)?1:-1)*pow((r-1.0)/(p-r),e); }
  if(poly==0) return pow(p,-e);
  if((poly==1&&p%4!=1)||(poly==3&&p%3!=1)) return 0;
  double b = poly==2 ? 1.0/(p-2.0) : 1.0/(1-2.0/p); return pow(p,-e)*(1+((e%2)?1:-1)*pow(b,e));
}
int main(int argc,char**argv){
  poly=atoi(argv[1]); double nlo=atof(argv[2]), nhi=atof(argv[3]); int ns=atoi(argv[4]); double d=atof(argv[5]); long P0=atol(argv[6]);
  double n=nhi; double X = poly==4? n*n*n+2 : poly==5? n*n*n-3*n+1 : poly==2? n : poly==1? n*n+1 : poly==3? n*n+n+1 : n*n, T=log(X), A = poly==4? 1.2985395576 : poly==5? 2.9783198573 : poly==2? 1.3203236316 : poly==1?1.3728134628: poly==3? 2.2414655071 : 1.0;
  double amax=0; for(int i=7;i<argc;i++){double a=atof(argv[i]); if(a>amax)amax=a;}
  long Y=(long)pow(n,amax)+1; if(Y<P0) Y=P0; char*c=malloc(Y+1); memset(c,1,Y+1); c[0]=c[1]=0;
  for(long i=2;i*i<=Y;i++) if(c[i]) for(long j=i*i;j<=Y;j+=i) c[j]=0;
  long K=(long)((T+0.5)/d)+100, kt=(long)floor(T/d+0.5);
  double *lam=calloc(K+1,8), *M=calloc(K+1,8), *S=calloc(K+1,8), *S2=calloc(K+1,8);
  for(int ai=7;ai<argc;ai++){ double a=atof(argv[ai]); double tot=0;
   for(int si=0;si<ns;si++){ double n1=nlo+(nhi-nlo)*si/ns, n2=nlo+(nhi-nlo)*(si+1)/ns, nm=(n1+n2)/2; double y=pow(nm,a);
    /* small primes: exact measure S (masses per bin) */
    memset(S,0,(K+1)*8); S[0]=1;
    for(long p=2;p<=P0&&p<=y;p++){ if(!c[p]||wloc(p,1)==0) continue; double lp=log(p);
      if(poly==2&&p==2) memset(S2,0,(K+1)*8); else memcpy(S2,S,(K+1)*8);
      for(int e=1;e*lp<T+0.5;e++){ double w=wloc(p,e); if(w==0||w<1e-300) break; long sh=(long)floor(e*lp/d+0.5);
        for(long k=K;k>=sh;k--) S2[k]+=w*S[k-sh]; }
      memcpy(S,S2,(K+1)*8);
    }
    /* large primes: recursion */
    memset(lam,0,(K+1)*8); int any=0;
    for(long p=P0+1;p<=y;p++){ if(!c[p]) continue; double lp=log(p);
      for(int e=1;e*lp<T+0.5;e++){ double ce=cloc(p,e); if(ce==0) break; long k=(long)floor(e*lp/d+0.5); lam[k]+=ce*lp; any=1; if(fabs(ce)<1e-300) break;} }
    memset(M,0,(K+1)*8); M[0]=1.0/d;
    if(any) for(long k=1;k<=K;k++){ double s=0; for(long j=1;j<=k;j++) if(lam[j]!=0) s+=M[k-j]*lam[j]; M[k]=s/(k*d); }
    double pw = poly==2?1: poly>=4?3:2; long k1=(long)floor(pw*log(n1)/d+0.5), k2=(long)floor(pw*log(n2)/d+0.5); double dens=0, wt=0;
    for(long kk=k1;kk<=k2;kk++){ double s=0; for(long j=0;j<=kk;j++) if(S[j]!=0) s+=S[j]*M[kk-j]; double ww = poly==2? exp(kk*d)/(kk*d) : exp(kk*d/pw); dens+=s*ww; wt+=ww; }
    tot+=dens/wt/ns;
   }
    printf("%g %g %.4f %.7e\n", nlo, nhi, a, A*tot); fflush(stdout);
  }
}
