// Exact mu(N) via maximal prime sets below incumbent cost (method of Dec-2026
// verified submissions for N<=78; here extended beyond).
// mu(N)=c iff incumbent cover cost c and no prime set maximal below c covers.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
static double now(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
typedef unsigned __int128 u128;
static int N,np; static int primes[64];
static u128 classmask[64][128]; static u128 fullmask;
static int pop128(u128 x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
static int ctz128(u128 x){uint64_t lo=x; if(lo)return __builtin_ctzll(lo); return 64+__builtin_ctzll((uint64_t)(x>>64));}
static unsigned long long rngs=88172645463325252ULL;
static double rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return (rngs>>11)*(1.0/9007199254740992.0);}
static double greedy(double noise,int*out){
 u128 covered=0;uint64_t used=0;double cost=0;
 for(int j=0;j<np;j++)out[j]=-1;
 while(covered!=fullmask){double bs=-1;int bj=-1,ba=-1;
  for(int j=0;j<np;j++){if(used>>j&1)continue;int p=primes[j];
   for(int a=0;a<p;a++){int nc=pop128(classmask[j][a]&~covered);if(!nc)continue;
     double s=nc*p*(1.0+noise*(rnd()-0.5)); if(s>bs){bs=s;bj=j;ba=a;}}}
  if(bj<0)return 1e100;
  covered|=classmask[bj][ba];used|=1ULL<<bj;cost+=1.0/primes[bj];out[bj]=ba;}
 return cost;
}
static int initchoice[64]; static double initcost;
static double anneal(int iters,int*out){
 int ch[64]; memcpy(ch,initchoice,sizeof ch); double c=initcost; int cnt[128]={0};
 for(int j=0;j<np;j++)if(ch[j]>=0)for(int n=1;n<=N;n++)if(n%primes[j]==ch[j])cnt[n-1]++;
 int uncovered=0;for(int i=0;i<N;i++)if(!cnt[i])uncovered++;
 double lambda=3.0; int bestch[64]; double bestc=uncovered?1e100:c; memcpy(bestch,ch,sizeof ch);
 for(int it=0;it<iters;it++){
  double T=0.02*(1.0-(double)it/iters)+0.0002;
  int j=(int)(rnd()*np);if(j>=np)j=np-1;int p=primes[j];
  int old=ch[j];int nw=(int)(rnd()*(p+1))-1;if(nw==old)continue;
  double dcost=(nw>=0?1.0/p:0)-(old>=0?1.0/p:0);int dunc=0;
  if(old>=0)for(int n=1;n<=N;n++)if(n%p==old&&cnt[n-1]==1)dunc++;
  if(nw>=0)for(int n=1;n<=N;n++)if(n%p==nw&&cnt[n-1]==0)dunc--;
  double dE=dcost+lambda*dunc/N;
  if(dE<=0||rnd()<exp(-dE/T)){
   if(old>=0)for(int n=1;n<=N;n++)if(n%p==old)cnt[n-1]--;
   if(nw>=0)for(int n=1;n<=N;n++)if(n%p==nw)cnt[n-1]++;
   ch[j]=nw;c+=dcost;uncovered+=dunc;
   if(!uncovered&&c<bestc){bestc=c;memcpy(bestch,ch,sizeof ch);}
  }
 }
 memcpy(out,bestch,sizeof bestch); return bestc;
}
// cover test for allowed set P, with sibling barring + exact capacity.
// returns 1 cover, 0 no cover, -1 node limit exceeded
static uint64_t allowed; static int coverchoice[64]; static long long covernodes,node_limit;
static int cover_dfs(u128 covered,uint64_t used,u128*barred){
 if(++covernodes>node_limit)return -1;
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
  coverchoice[j]=a;
  int r=cover_dfs(covered|classmask[j][a],used|(1ULL<<j),barred2);
  if(r==1)return 1;
  coverchoice[j]=-1;
  if(r==-1)return -1;
  barred2[j]|=(u128)1<<a;}
 return 0;
}
static int can_cover(uint64_t P,int*out,long long limit){
 allowed=P; covernodes=0; node_limit=limit;
 for(int j=0;j<np;j++)coverchoice[j]=-1;
 u128 barred[64]={0};
 int ok=cover_dfs(0,0,barred);
 if(ok==1)memcpy(out,coverchoice,sizeof coverchoice);
 return ok;
}
// enumerate maximal sets below c; if one covers, store and return 1
static double Cbound; static long long maximal_count,capacity_excluded;
static int foundchoice[64]; static double foundcost;
static int enum_dfs(int j,uint64_t P,double cost){
 if(j==np){
  // maximal?
  for(int t=0;t<np;t++)if(!(P>>t&1)&&cost+1.0/primes[t]<Cbound-1e-12)return 0;
  maximal_count++;
  int cap=0;for(int t=0;t<np;t++)if(P>>t&1)cap+=(N-1)/primes[t]+1;
  if(cap<N){capacity_excluded++;return 0;}
  int out[64];
  int r=can_cover(P,out,200000000LL);
  if(r==-1){printf("UNKNOWN cover test node limit\n");exit(2);}
  if(r==1){memcpy(foundchoice,out,sizeof out);foundcost=cost;return 1;}
  return 0;
 }
 int p=primes[j];
 // include if cost stays below bound
 if(cost+1.0/p<Cbound-1e-12){ if(enum_dfs(j+1,P|(1ULL<<j),cost+1.0/p))return 1; }
 // exclude: only possible if final cost can reach Cbound-1/p; upper bound final cost
 // = cost + sum_{t>j}1/primes[t] (but capped below Cbound) -> always possible unless
 // even adding everything below bound... simple prune: if cost+1.0/p<Cbound and
 // sum of remaining reciprocals + cost + 1.0/p < Cbound then p could still be added
 // to any completion, so exclusion cannot be maximal.
 double rem=0;for(int t=j+1;t<np;t++)rem+=1.0/primes[t];
 if(cost+rem+1.0/p>=Cbound-1e-12){ if(enum_dfs(j+1,P,cost))return 1; }
 return 0;
}
int main(int argc,char**argv){
 N=atoi(argv[1]);
 int iscomp[1000]={0};
 for(int i=2;i<=N;i++)if(!iscomp[i]){primes[np++]=i;for(int j=i*i;j<=N;j+=i)iscomp[j]=1;}
 fullmask=((u128)1<<N)-1;
 for(int j=0;j<np;j++)for(int n=1;n<=N;n++)classmask[j][n%primes[j]]|=(u128)1<<(n-1);
 double best=1e100;int bestchoice[64];
 uint64_t all=(np==64?~0ULL:((1ULL<<np)-1));
 // incumbent candidates in priority order: omit {2,q}, then {3,q},
 // then {2,q,r} and {3,q,r} with cost below current best.
 // Node limit per test; unknown tests are skipped (incumbent only).
 for(int pass=0;pass<2;pass++){
  for(int b=0;b<np;b++)for(int d=0;d<np;d++){
   int a=(pass%2==0)?0:1; // omit prime 2 (index0) or 3 (index1)
   if(b==a||d==a)continue;
   if(pass<2&&d!=b)continue;
   if(pass>=2&&d<=b)continue;
   uint64_t P=all&~(1ULL<<a)&~(1ULL<<b)&~(1ULL<<d);
   double c=0;for(int j=0;j<np;j++)if(P>>j&1)c+=1.0/primes[j];
   if(c>=best)continue;
   int ch[64]; int r=can_cover(P,ch,2000000LL);
   if(r==1){best=c;memcpy(bestchoice,ch,sizeof ch);
    printf("  incumbent %.12f omit %d %d %d\n",best,primes[a],primes[b],primes[d]);fflush(stdout);}
  }
 }
 if(best>1e90){printf("no incumbent found\n");return 1;}
 printf("N=%d incumbent=%.12f\n",N,best);fflush(stdout);
 double t0=now();
 while(1){
  Cbound=best;maximal_count=0;capacity_excluded=0;covernodes=0;
  int found=enum_dfs(0,0,0);
  printf("  round bound=%.12f maximal=%lld cap_excl=%lld covernodes=%lld found=%d time=%.1f\n",
    Cbound,maximal_count,capacity_excluded,covernodes,found,now()-t0);fflush(stdout);
  if(!found)break;
  best=foundcost;memcpy(bestchoice,foundchoice,sizeof bestchoice);
 }
 printf("N=%d mu=%.12f time=%.2f\nwitness:",N,best,now()-t0);
 for(int j=0;j<np;j++)if(bestchoice[j]>=0)printf(" %d:%d",primes[j],bestchoice[j]);
 printf("\n");
 return 0;
}
