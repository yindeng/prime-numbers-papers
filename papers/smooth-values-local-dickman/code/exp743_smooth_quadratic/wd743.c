/* Exp 743: weighted-Dickman model, hybrid: exact sequential convolution of local factors for p <= P0, log-derivative recursion
   for P0 < p <= y. P(f(n) is n^a-smooth) = A * density at log f of prod_{p<=y} (sum_e w_p(e) delta_{e log p}),
   w_p(e) = P(v_p(f) = e)/P(v_p(f) = 0).  poly 0: integers of size n^2 (A = 1); 1: n^2+1; 3: n^2+n+1.
   usage: wd743 POLY NLO NHI NSUB delta P0 a1 a2 ...  (average over n in [NLO, NHI], NSUB subranges, y = n_mid^a,
   density averaged over the subrange's log f window with weight proportional to dn) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static int poly;
/* local weights w_p(e) for e = 0..; returns 0 if p never divides */
static double wloc(long p,int e){
  if(e==0) return 1;
  if(poly==0) return pow(p,-e);
  if(poly==1){ if(p==2) return e==1?1:0; if(p%4!=1) return 0; return 2*(1-1.0/p)/(1-2.0/p)*pow(p,-e); }
  if(p==3) return e==1?0.5:0; if(p%3!=1) return 0; return 2*(1-1.0/p)/(1-2.0/p)*pow(p,-e);
}
/* log-derivative coefficient c_e (lambda(p^e) = c_e log p) */
static double cloc(long p,int e){
  if(poly==0) return pow(p,-e);
  if((poly==1&&p%4!=1)||(poly==3&&p%3!=1)) return 0;
  double b=1.0/(1-2.0/p); return pow(p,-e)*(1+((e%2)?1:-1)*pow(b,e));
}
int main(int argc,char**argv){
  poly=atoi(argv[1]); double nlo=atof(argv[2]), nhi=atof(argv[3]); int ns=atoi(argv[4]); double d=atof(argv[5]); long P0=atol(argv[6]);
  double n=nhi; double X = poly==1? n*n+1 : poly==3? n*n+n+1 : n*n, T=log(X), A = poly==1?1.3728134628: poly==3? 2.2414655071 : 1.0;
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
      memcpy(S2,S,(K+1)*8);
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
    long k1=(long)floor(log(n1*n1)/d+0.5), k2=(long)floor(log(n2*n2)/d+0.5); double dens=0, wt=0;
    for(long kk=k1;kk<=k2;kk++){ double s=0; for(long j=0;j<=kk;j++) if(S[j]!=0) s+=S[j]*M[kk-j]; double ww=exp(kk*d/2); dens+=s*ww; wt+=ww; }
    tot+=dens/wt/ns;
   }
    printf("%g %g %.4f %.7e\n", nlo, nhi, a, A*tot); fflush(stdout);
  }
}
