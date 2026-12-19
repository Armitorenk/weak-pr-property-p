// read graph6 lines (n<=16) from stdin; print lines with matching deficiency >= MINDEF
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
static int n, adj[16];
static int memo[1<<16]; static int memostamp[1<<16]; static int stamp=1;
static int mm(int mask){ // max matching size within mask
  if(!mask) return 0;
  if(memostamp[mask]==stamp) return memo[mask];
  int v=__builtin_ctz(mask); int rest=mask&~(1<<v);
  int best=mm(rest);
  int c=adj[v]&rest;
  while(c){int u=__builtin_ctz(c); c&=c-1; int r=1+mm(rest&~(1<<u)); if(r>best) best=r;}
  memostamp[mask]=stamp; memo[mask]=best; return best;
}
int main(int argc,char**argv){
  int mindef=atoi(argv[1]); char line[256];
  while(fgets(line,sizeof line,stdin)){
    n=line[0]-63; memset(adj,0,sizeof adj);
    int k=0, bitpos=0; const char*p=line+1;
    int v=0,b=-1;
    for(int j=1;j<n;j++) for(int i=0;i<j;i++){
      if(b<0){v=(*p++)-63;b=5;}
      if((v>>b)&1){adj[i]|=1<<j;adj[j]|=1<<i;}
      b--;
    }
    // greedy
    int used=0,m=0;
    for(int x=0;x<n;x++){ if(used>>x&1) continue; int c=adj[x]&~used; if(c){int u=__builtin_ctz(c); used|=(1<<x)|(1<<u); m++;}}
    if(n-2*m<mindef) continue;
    stamp++; int M=mm((1<<n)-1);
    if(n-2*M>=mindef) fputs(line,stdout);
  }
}
