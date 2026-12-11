/* Exp 747: model for P(n^2-1 = (n-1)(n+1) y-smooth) = P(n-1, n+1 both y-smooth), gap-2 pair (moved/adapted from exp746 cs746.c), the exp 743-745 weighted-Dickman model with the exact joint local law
   of (n, n+1): at odd p, P(v_p(n) = e, p does not divide n+1) = (1 - 1/p) p^-e (e >= 1), the same for n+1, and p never
   divides both, so the joint factor is 1 + W_p(x) + W_p(y) with W_p = sum_e c_p p^-e x^e, c_p = (1 - 1/p)/(1 - 2/p);
   at 2 exactly one of n, n+1 is even, v_2 = e with probability 2^-(e+1) for each side (absolute weights).
   P(both) = 4 C_2 D(ln n, ln n), D the density per unit area of prod_{p <= y} (joint factor) on the log-log plane.
   Primes p <= min(y, P0): exact 2D convolution on a grid of step d. Primes P0 < p <= y: the product of the two 1D
   log-derivative recursions (c_e = p^-e + (-1)^(e+1) beta^e, beta = 1/(p(p - 2))) minus the first-order cross term
   sum_p (c_p/p)^2 D_p, D_p the density at the diagonal shifted by ln p in both coordinates.
   Marginal: P(n y-smooth) = the plain integer model (A = 1), same grid. R = joint/marginal^2.
   usage: cs746 NLO NHI delta P0 a1 a2 ...  (y = sqrt(NLO NHI)^a fixed per a; density averaged over ln n in
   [ln NLO, ln NHI] with weight n). Output: a y joint marginal R cross */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static long K; static double d; static char *cp;
static void rec1(double y,long P0,int odd,double *M){ /* 1D large-prime measure (primes in (P0, y]) */
  double *lam=calloc(K+1,8); double T=K*d; int any=0;
  for(long p=P0+1;p<=y;p++){ if(!cp[p]) continue; double lp=log(p), b= odd? 1.0/(p*(p-2.0)):0;
    for(int e=1;e*lp<T+0.2;e++){ double ce=pow(p,-e)+((e%2)?1:-1)*pow(b,e); if(fabs(ce)<1e-300) break; long ix=(long)floor(e*lp/d+0.5); if(ix>K) break; lam[ix]+=ce*lp; any=1; } }
  memset(M,0,(K+1)*8); M[0]=1.0/d; if(any) for(long k=1;k<=K;k++){ double s=0; for(long j=1;j<=k;j++) if(lam[j]!=0) s+=M[k-j]*lam[j]; M[k]=s/(k*d); }
  free(lam);
}
int main(int argc,char**argv){
  double nlo=atof(argv[1]),nhi=atof(argv[2]); d=atof(argv[3]); long P0=atol(argv[4]);
  double nm=sqrt(nlo*nhi), T=log(nhi); K=(long)((T+0.2)/d)+2;
  double amax=0; for(int i=5;i<argc;i++){double a=atof(argv[i]); if(a>amax)amax=a;}
  long Y=(long)pow(nm,amax)+2; if(Y<P0) Y=P0; cp=malloc(Y+1); memset(cp,1,Y+1); cp[0]=cp[1]=0;
  for(long i=2;i*i<=Y;i++) if(cp[i]) for(long j=i*i;j<=Y;j+=i) cp[j]=0;
  long kt1=(long)floor(log(nlo)/d+0.5), kt2=(long)floor(log(nhi)/d+0.5); double *wt=malloc((kt2-kt1+1)*8), ws=0;
  for(long k=kt1;k<=kt2;k++){ wt[k-kt1]=exp(k*d); ws+=wt[k-kt1]; } for(long k=kt1;k<=kt2;k++) wt[k-kt1]/=ws;
  long KK=(K+1)*(K+1); double *S=malloc(KK*8),*N=malloc(KK*8),*M=malloc((K+1)*8),*Mi=malloc((K+1)*8),*S1=malloc((K+1)*8),*row=malloc((K+1)*8);
  double ylast=-1;
  for(int ai=5;ai<argc;ai++){ double a=atof(argv[ai]), y=pow(nm,a); long pmax= y<P0? (long)y : P0;
    if(pmax!=ylast){ /* exact 2D small-prime measure */
      memset(S,0,KK*8); S[0]=1;
      /* p = 2 (gap-2 kernel): n even -> both factors odd (atom at (0,0), mass 1/2); n odd -> both even, consecutive
         evens, one has v2 = 1 and the other v2 = e >= 2 with P = 2^-(e-1), ordering 50/50: atoms (1,e),(e,1) each
         mass 2^-(e+1). This is a correlated 2D kernel K2; convolve S (= delta_0) with it. */
      { memset(N,0,KK*8); N[0]=0.5; long s1=(long)floor(log(2)/d+0.5);
        for(int e=2;e*log(2)<T+0.2;e++){ double w=pow(2,-(e+1)); long se=(long)floor(e*log(2)/d+0.5); if(se>K) break; N[s1*(K+1)+se]+=w; N[se*(K+1)+s1]+=w; }
        double *t=S; S=N; N=t; }
      for(long p=3;p<=pmax;p++){ if(!cp[p]) continue; double lp=log(p), c=(1-1.0/p)/(1-2.0/p); memcpy(N,S,KK*8);
        for(int e=1;e*lp<T+0.2;e++){ double w=c*pow(p,-e); if(w<1e-14) break; long sh=(long)floor(e*lp/d+0.5); if(sh>K) break;
          for(long i=K;i>=sh;i--){ double *Ni=N+i*(K+1), *Si=S+(i-sh)*(K+1); for(long j=0;j<=K;j++) Ni[j]+=w*Si[j]; }
          for(long i=0;i<=K;i++){ double *Ni=N+i*(K+1), *Si=S+i*(K+1); for(long j=K;j>=sh;j--) Ni[j]+=w*Si[j-sh]; } }
        double *t=S; S=N; N=t; }
      ylast=pmax; }
    rec1(y,P0,1,M);
    /* E(m) = sum_ij S[i][j] M[m-i] M[m-j] on the diagonal, for the window and (if large primes) shifted points */
    long mlo= y>P0? kt1-(long)floor(log(y)/d+0.5)-1 : kt1; if(mlo<0) mlo=0;
    double *E=calloc(K+1,8);
    for(long m=mlo;m<=kt2;m++){ double s=0; for(long i=0;i<=m;i++){ double r=0; double *Si=S+i*(K+1); for(long j=0;j<=m;j++) if(Si[j]!=0) r+=Si[j]*M[m-j]; s+=M[m-i]*r; } E[m]=s; }
    double joint=0, cross=0;
    for(long k=kt1;k<=kt2;k++){ double cr=0;
      if(y>P0) for(long p=P0+1;p<=y;p++){ if(!cp[p]) continue; double c=(1-1.0/p)/(1-2.0/p); long sh=(long)floor(log(p)/d+0.5); if(k-sh>=0) cr+=c*c/((double)p*p)*E[k-sh]; }
      joint+=wt[k-kt1]*(E[k]-cr); cross+=wt[k-kt1]*cr; }
    /* marginal: exact integers <= pmax, recursion above */
    memset(S1,0,(K+1)*8); S1[0]=1;
    for(long p=2;p<=pmax;p++){ if(!cp[p]) continue; double lp=log(p); memcpy(row,S1,(K+1)*8);
      for(int e=1;e*lp<T+0.2;e++){ double w=pow(p,-e); if(w<1e-14) break; long sh=(long)floor(e*lp/d+0.5); if(sh>K) break; for(long k=K;k>=sh;k--) row[k]+=w*S1[k-sh]; }
      memcpy(S1,row,(K+1)*8); }
    rec1(y,P0,0,Mi); double marg=0;
    for(long k=kt1;k<=kt2;k++){ double s=0; for(long j=0;j<=k;j++) s+=S1[j]*Mi[k-j]; marg+=wt[k-kt1]*s; }
    double rawjoint=joint; joint*=4*0.6601618158468696; cross*=4*0.6601618158468696;
    printf("%.4f %.6g %.7e %.7e %.6f %.3e %.7e\n",a,y,joint,marg,joint/(marg*marg),cross/joint,rawjoint); fflush(stdout); free(E); }
}
