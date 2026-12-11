/* Exp 745: largest prime factor of f(n) for the cubics f = n^3 + 2 (POLY 4) and n^3 - 3n + 1 (POLY 5), n in [N0, N1)
   (N1 <= 6e7 so f < 2^128). Sieve: for every prime p <= N1, the roots of f mod p (brute force for p < 50,
   Cantor-Zassenhaus otherwise), divide f(n) by p while divisible. A cofactor > 1 has all prime factors > N1 >= n.
   Output: histogram of a = ln P+ / ln n in bins of 0.0005 on [0, 1], with bin 2000+ = above.
   usage: pc745 POLY N0 N1 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
typedef unsigned long long u64; typedef unsigned __int128 u128;
static u64 P;
static u64 mm(u64 a,u64 b){ return (u128)a*b%P; }
static u64 pw(u64 b,u64 e){ u64 r=1; b%=P; while(e){ if(e&1) r=mm(r,b); b=mm(b,b); e>>=1;} return r; }
static u64 inv(u64 a){ return pw(a,P-2); }
/* polys as arrays c[0..d], degree d, monic not required */
static int deg(u64*c,int d){ while(d>=0&&c[d]==0) d--; return d; }
static int pmod(u64*a,int da,u64*b,int db){ /* a <- a mod b, returns degree */
  u64 ib=inv(b[db]);
  for(int i=da;i>=db;i--){ if(!a[i]) continue; u64 q=mm(a[i],ib); for(int j=0;j<=db;j++) a[i-db+j]=(a[i-db+j]+P-mm(q,b[j]))%P; }
  return deg(a,db-1);
}
static int pgcd(u64*a,int da,u64*b,int db,u64*g){ u64 x[8],y[8]; memcpy(x,a,8*8); memcpy(y,b,8*8);
  while(db>=0){ da=pmod(x,da,y,db); u64 t[8]; memcpy(t,x,64); memcpy(x,y,64); memcpy(y,t,64); int td=da; da=db; db=td; }
  memcpy(g,x,64); return da; }
/* r <- (x+delta)^e mod f (deg f = d <= 3) */
static int powmod(u64 delta,u64 e,u64*f,int d,u64*r){
  u64 b[8]={0},res[8]={0}; b[0]=delta%P; b[1]=1; int db=deg(b,1); if(db>=d) db=pmod(b,db,f,d); res[0]=1; int dr=0;
  while(e){ if(e&1){ u64 t[8]={0}; for(int i=0;i<=dr;i++) for(int j=0;j<=db;j++) t[i+j]=(t[i+j]+mm(res[i],b[j]))%P; int dt=deg(t,dr+db); if(dt>=d) dt=pmod(t,dt,f,d); memcpy(res,t,64); dr=dt<0?0:dt; }
    u64 t[8]={0}; for(int i=0;i<=db;i++) for(int j=0;j<=db;j++) t[i+j]=(t[i+j]+mm(b[i],b[j]))%P; int dt=deg(t,2*db); if(dt>=d) dt=pmod(t,dt,f,d); memcpy(b,t,64); db=dt<0?0:dt; e>>=1; }
  memcpy(r,res,64); return dr; }
static int roots(u64*f,int d,u64*out){ /* f squarefree, splits completely or we take only the linear part */
  if(d<=0) return 0;
  if(d==1) { out[0]=(P-mm(f[0],inv(f[1])))%P; return 1; }
  for(u64 delta=1;;delta++){ u64 h[8]; int dh=powmod(delta,(P-1)/2,f,d,h); h[0]=(h[0]+P-1)%P; dh=deg(h,dh<0?0:dh); if(dh<0) continue;
    u64 g[8]; int dg=pgcd(f,d,h,dh,g); if(dg<=0||dg>=d) continue;
    u64 q[8]={0},a[8]; memcpy(a,f,64); u64 ig=inv(g[dg]); /* q = f / g */
    for(int i=d;i>=dg;i--){ u64 c=mm(a[i],ig); q[i-dg]=c; for(int j=0;j<=dg;j++) a[i-dg+j]=(a[i-dg+j]+P-mm(c,g[j]))%P; }
    int n1=roots(g,dg,out); return n1+roots(q,d-dg,out+n1); }
}
int main(int argc,char**argv){
  int poly=atoi(argv[1]); u64 N0=strtoull(argv[2],0,10), N1=strtoull(argv[3],0,10), L=N1-N0;
  char*c=malloc(N1+1); memset(c,1,N1+1); c[0]=c[1]=0; for(u64 i=2;i*i<=N1;i++) if(c[i]) for(u64 j=i*i;j<=N1;j+=i) c[j]=0;
  u128 *v=malloc(L*16); uint32_t *mx=calloc(L,4);
  for(u64 i=0;i<L;i++){ u128 n=N0+i; v[i]= poly==4? n*n*n+2 : n*n*n-3*n+1; mx[i]=1; }
  for(u64 p=2;p<=N1;p++){ if(!c[p]) continue; P=p; u64 r[3]; int nr=0;
    if(p<50){ for(u64 x=0;x<p;x++){ u64 fx= poly==4? (x*x*x+2)%p : (x*x*x+3*p*p-3*x+1)%p; if(!fx) r[nr++]=x; } }
    else { u64 f[8]={0}; if(poly==4){ f[0]=2; } else { f[0]=1; f[1]=p-3; } f[3]=1;
      /* linear part: g = gcd(f, x^p - x) */
      u64 h[8]; int dh=powmod(0,p,f,3,h); h[1]=(h[1]+p-1)%p; dh=deg(h,dh>1?dh:1); u64 g[8]; int dg= dh<0? 3 : pgcd(f,3,h,dh,g); if(dh<0) memcpy(g,f,64);
      if(dg>0) nr=roots(g,dg,r); }
    for(int k=0;k<nr;k++){ u64 st=(r[k]+p-N0%p)%p; for(u64 i=st;i<L;i+=p){ if(v[i]%p) { fprintf(stderr,"bad root %llu %llu\n",p,r[k]); exit(1);} while(v[i]%p==0) v[i]/=p; mx[i]=p; } } }
  static long H[2001]; int dump=getenv("DUMP")!=0; for(u64 i=0;i<L;i++){ if(dump) printf("D %llu %u %d\n",N0+i,mx[i],v[i]>1); int b; if(v[i]>1) b=2000; else { double a=log((double)mx[i])/log((double)(N0+i)); b=(int)(a/0.0005); if(b>2000)b=2000; } H[b]++; }
  printf("# poly %d n [%llu, %llu) values %llu\n",poly,N0,N1,L); for(int b=0;b<=2000;b++) if(H[b]) printf("%d %ld\n",b,H[b]);
}
