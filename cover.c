// cover test: can prime set P (all primes <=N minus omissions) cover [1,N]?
// usage: cover N omit1,omit2,...
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
typedef unsigned __int128 u128;
static int N,np,primes[64]; static u128 classmask[64][128],fullmask;
static int pop128(u128 x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
static int ctz128(u128 x){uint64_t lo=x;if(lo)return __builtin_ctzll(lo);return 64+__builtin_ctzll((uint64_t)(x>>64));}
static uint64_t allowed; static int choice[64]; static long long nodes;
static double now(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static int dfs(u128 covered,uint64_t used,u128*barred){
 nodes++;
 if(covered==fullmask)return 1;
 u128 unc=fullmask&~covered; int U=pop128(unc);
 int cap=0;
 for(int j=0;j<np;j++){if(!(allowed>>j&1)||(used>>j&1))continue;
  int cnt[128]={0}; u128 u=unc;
  while(u){int n=ctz128(u)+1;u&=u-1;int a=n%primes[j];
   if(!((barred[j]>>a)&1))cnt[a]++;}
  int mx=0;for(int a=0;a<primes[j];a++)if(cnt[a]>mx)mx=cnt[a];
  cap+=mx; if(cap>=U)break;}
 if(cap<U)return 0;
 int n=ctz128(unc)+1;
 int cand[64],nc=0,nw[64];
 for(int j=0;j<np;j++){if(!(allowed>>j&1)||(used>>j&1))continue;
  int a=n%primes[j]; if((barred[j]>>a)&1)continue;
  cand[nc]=j;nw[nc]=pop128(classmask[j][a]&unc);nc++;}
 for(int i=1;i<nc;i++){int c=cand[i],v=nw[i],t=i-1;
  while(t>=0&&nw[t]<v){nw[t+1]=nw[t];cand[t+1]=cand[t];t--;}nw[t+1]=v;cand[t+1]=c;}
 u128 barred2[64]; memcpy(barred2,barred,sizeof barred2);
 for(int i=0;i<nc;i++){int j=cand[i];int a=n%primes[j];
  choice[j]=a;
  if(dfs(covered|classmask[j][a],used|(1ULL<<j),barred2))return 1;
  choice[j]=-1;
  barred2[j]|=(u128)1<<a;}
 return 0;
}
int main(int argc,char**argv){
 N=atoi(argv[1]); int omit[64]={0};
 if(argc>2){char*s=strtok(argv[2],",");while(s){omit[atoi(s)]=1;s=strtok(NULL,",");}}
 int iscomp[1000]={0};
 for(int i=2;i<=N;i++)if(!iscomp[i]){primes[np++]=i;for(int j=i*i;j<=N;j+=i)iscomp[j]=1;}
 fullmask=((u128)1<<N)-1;
 allowed=0; double cost=0;
 for(int j=0;j<np;j++){for(int n=1;n<=N;n++)classmask[j][n%primes[j]]|=(u128)1<<(n-1);
  if(!omit[primes[j]]){allowed|=1ULL<<j;cost+=1.0/primes[j];}}
 for(int j=0;j<np;j++)choice[j]=-1;
 u128 barred[64]={0}; double t0=now();
 int ok=dfs(0,0,barred);
 printf("N=%d cost=%.12f cover=%d nodes=%lld time=%.2f\n",N,cost,ok,nodes,now()-t0);
 if(ok){printf("witness:");for(int j=0;j<np;j++)if(choice[j]>=0)printf(" %d:%d",primes[j],choice[j]);printf("\n");}
 return 0;
}
