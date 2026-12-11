// Experiment 75: list the S-integers (all prime factors p = 1 mod 5) up to X, as uint32.
// usage: sieve75 X out.bin
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
int main(int argc,char**argv){
    uint64_t X=strtoull(argv[1],0,10);
    uint8_t *comp=calloc(X/16+2,1);   // composite flags for odd numbers: bit for n=2k+1 -> k
    #define ISC(n) (comp[((n)>>1)>>3]&(1<<(((n)>>1)&7)))
    #define SETC(n) (comp[((n)>>1)>>3]|=(1<<(((n)>>1)&7)))
    for(uint64_t p=3;p*p<=X;p+=2){ if(ISC(p))continue; for(uint64_t m=p*p;m<=X;m+=2*p)SETC(m); }
    uint8_t *bad=calloc(X/8+2,1);     // bad[n]: n has a prime factor not = 1 mod 5
    #define ISB(n) (bad[(n)>>3]&(1<<((n)&7)))
    #define SETB(n) (bad[(n)>>3]|=(1<<((n)&7)))
    for(uint64_t m=2;m<=X;m+=2)SETB(m);
    for(uint64_t p=3;p<=X;p+=2){ if(ISC(p))continue; if(p%5==1)continue; for(uint64_t m=p;m<=X;m+=p)SETB(m); }
    FILE*f=fopen(argv[2],"wb"); uint64_t cnt=0; uint32_t buf[1<<16]; int nb=0;
    for(uint64_t n=1;n<=X;n++){ if(!ISB(n)){ buf[nb++]=(uint32_t)n; cnt++; if(nb==(1<<16)){fwrite(buf,4,nb,f);nb=0;} } }
    fwrite(buf,4,nb,f); fclose(f);
    printf("X=%llu S-integers=%llu\n",(unsigned long long)X,(unsigned long long)cnt);
    return 0;
}
