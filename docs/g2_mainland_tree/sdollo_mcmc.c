/* 確率的Dollo（獲得率は積分消去、喪失率 mu=1 で時間の単位を決める）＋等時樹＋Yule事前の MCMC。
   尤度は Babel の ALSTreeLikelihood＋AnyTipObservationProcess（integrateGainRate）と同じ形。check_likelihood.py で BEAST の記録と照合する。
   使い方: sdollo_mcmc <data> <out> <steps> <every> <seed> <prior_only 0|1>    |   sdollo_mcmc <data> eval < trees(節の親と高さ)
   data: 1行目 n m、続いて n 行（長さ m の 0/1/? ）。列の並びはそのまま。 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define MAXN 130
static int n,m,N,root,par[MAXN],ch[MAXN][2]; static double h[MAXN],lam=10; static double *F[MAXN],*I[MAXN],*acc; static double *wt; static int M0;
static uint64_t s[4]; static uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static uint64_t nx(void){uint64_t r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}
static double U(void){return ((nx()>>11)+0.5)*(1.0/9007199254740992.0);} static int R(int k){return (int)(U()*k);}
static void seedr(uint64_t x){for(int i=0;i<4;i++){x+=0x9e3779b97f4a7c15ULL;uint64_t z=x;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;s[i]=z^(z>>31);}}
static double gam(double k){double d=k-1.0/3,c=1/sqrt(9*d);for(;;){double x=sqrt(-2*log(U()))*cos(6.283185307179586*U()),v=1+c*x;if(v<=0)continue;v=v*v*v;if(log(U())<0.5*x*x+d-d*v+d*log(v))return d*v;}}
static int ord[MAXN];
static void order(void){int st[MAXN],t=0,k=0;st[t++]=root;while(t){int u=st[--t];ord[k++]=u;if(u>=n){st[t++]=ch[u][0];st[t++]=ch[u][1];}}}
static double loglik(void){ /* 根の上は平衡分（長さ無限の幹）。節vの枝で生まれて v まで残る重み 1-exp(-L) */
  order(); double q[MAXN],Lam=0; for(int j=0;j<m;j++)acc[j]=0;
  for(int k=N-1;k>=0;k--){int v=ord[k];
    if(v>=n){int a=ch[v][0],b=ch[v][1];double ea=exp(-(h[v]-h[a])),eb=exp(-(h[v]-h[b])),da=-expm1(-(h[v]-h[a])),db=-expm1(-(h[v]-h[b]));
      double *restrict Fv=F[v],*restrict Iv=I[v];const double *Fa=F[a],*Fb=F[b],*Ia=I[a],*Ib=I[b];
      for(int j=0;j<m;j++){Fv[j]=(ea*Fa[j]+da*Ia[j])*(eb*Fb[j]+db*Ib[j]);Iv[j]=Ia[j]*Ib[j];}
      q[v]=(da+ea*q[a])*(db+eb*q[b]);} else q[v]=0;
    double w=v==root?1.0:-expm1(-(h[par[v]]-h[v])); Lam+=w*(1-q[v]);
  }
  /* 列の1がすべて v の下にある節だけを数える: v の外の I の積が要る。前順で外側の積 O を作る */
  static double *O[MAXN]; if(!O[0]) for(int i=0;i<N;i++) O[i]=aligned_alloc(64,sizeof(double)*((m+7)/8*8));
  for(int k=0;k<N;k++){int v=ord[k];double *restrict Ov=O[v];
    if(v==root) for(int j=0;j<m;j++)Ov[j]=1; else {int p=par[v],b=ch[p][0]==v?ch[p][1]:ch[p][0];const double *Op=O[p],*Ib=I[b];for(int j=0;j<m;j++)Ov[j]=Op[j]*Ib[j];}
    double w=v==root?1.0:-expm1(-(h[par[v]]-h[v]));const double *Fv=F[v];for(int j=0;j<m;j++)acc[j]+=w*Ov[j]*Fv[j];}
  double L=0; for(int j=0;j<m;j++)L+=wt[j]*log(acc[j]); return L-M0*log(Lam);
}
static double tlen(void){double t=0;for(int i=0;i<N;i++)if(i!=root)t+=h[par[i]]-h[i];return t;}
static double lprior(void){return (n-1)*log(lam)-lam*tlen();}
static void repl(int p,int a,int b){ch[p][ch[p][0]==a?0:1]=b;par[b]=p;}
static int indesc(int x,int a){while(x>=0){if(x==a)return 1;x=par[x];}return 0;}
int main(int c,char**v){
  FILE*f=fopen(v[1],"r");int m1;if(fscanf(f,"%d %d",&n,&m1)!=2)return 1;char**sq=malloc(n*sizeof(char*));for(int i=0;i<n;i++){sq[i]=malloc(m1+1);if(fscanf(f,"%s",sq[i])!=1)return 1;}fclose(f);N=2*n-1;M0=m1;
  int *u=malloc(m1*sizeof(int));wt=calloc(m1+16,sizeof(double));m=0; /* 同じ列をまとめる */
  for(int j=0;j<m1;j++){int k;for(k=0;k<m;k++){int i;for(i=0;i<n;i++)if(sq[i][u[k]]!=sq[i][j])break;if(i==n)break;}if(k==m)u[m++]=j;wt[k]++;}
  size_t sz=sizeof(double)*((m+7)/8*8);for(int i=0;i<N;i++){F[i]=aligned_alloc(64,sz);I[i]=aligned_alloc(64,sz);}acc=aligned_alloc(64,sz);
  for(int i=0;i<n;i++)for(int j=0;j<m;j++){char x=sq[i][u[j]];F[i][j]=x!='0';I[i][j]=x!='1';}
  if(!strcmp(v[2],"eval")){for(;;){int cnt[MAXN]={0};for(int i=0;i<N;i++){if(scanf("%d %lf",&par[i],&h[i])!=2)return 0;if(par[i]<0)root=i;else ch[par[i]][cnt[par[i]]++]=i;}printf("%.6f\n",loglik());}}
  long steps=atol(v[3]),every=atol(v[4]);seedr(atoll(v[5]));int po=atoi(v[6]);
  {int act[MAXN],k=n;for(int i=0;i<n;i++){act[i]=i;h[i]=0;}double t=0;for(int x=n;x<N;x++){t+=-log(U())/(k*10.0);int a=R(k),b=R(k-1);if(b>=a)b++;ch[x][0]=act[a];ch[x][1]=act[b];par[act[a]]=par[act[b]]=x;h[x]=t;if(a>b){int q=a;a=b;b=q;}act[a]=x;act[b]=act[--k];}root=N-1;par[root]=-1;}
  double L=po?0:loglik(),P=lprior();FILE*o=fopen(v[2],"w");fprintf(o,"step\tloglik\troot\tlength\tlambda\ttree\n");
  long tr[7]={0},ac[7]={0};int sp[MAXN],sc[MAXN][2],sr;double sh[MAXN];
  for(long t=0;t<=steps;t++){
    if(t%every==0){fprintf(o,"%ld\t%.4f\t%.6f\t%.6f\t%.4f\t",t,L,h[root],tlen(),lam);for(int i=0;i<N;i++)fprintf(o,"%d:%.6g%s",par[i],h[i],i<N-1?",":"\n");}
    memcpy(sp,par,sizeof par);memcpy(sc,ch,sizeof ch);memcpy(sh,h,sizeof h);sr=root;double hr=0;int ok=1,mv;double z=U();
    if(z<0.30){mv=0;int x=n+R(n-1);if(x==root)ok=0;else{double lo=fmax(h[ch[x][0]],h[ch[x][1]]);h[x]=lo+U()*(h[par[x]]-lo);}}
    else if(z<0.35){mv=1;double lo=fmax(h[ch[root][0]],h[ch[root][1]]),g=exp((U()-0.5)*1.5);h[root]=lo+(h[root]-lo)*g;hr=log(g);}
    else if(z<0.40){mv=2;double g=exp((U()-0.5)*0.3);for(int i=n;i<N;i++)h[i]*=g;hr=(n-1)*log(g);}
    else if(z<0.62){mv=3;int p=n+R(n-1);if(p==root)ok=0;else{int g=par[p],q=ch[g][0]==p?ch[g][1]:ch[g][0],x=ch[p][R(2)];if(h[q]>=h[p])ok=0;else{repl(p,x,q);ch[g][0]=p;ch[g][1]=x;par[x]=g;}}}
    else if(z<0.72){mv=4;int i=R(N),j=R(N);if(i==root||j==root||i==j)ok=0;else{int a=par[i],b=par[j];if(a==b||a==j||b==i||h[i]>=h[b]||h[j]>=h[a])ok=0;else{repl(a,i,j);repl(b,j,i);}}}
    else if(z<0.97){mv=5;int i=R(N);if(i==root||par[i]==root)ok=0;else{int p=par[i],g=par[p],q=ch[p][0]==i?ch[p][1]:ch[p][0];double old=h[g]-fmax(h[i],h[q]);repl(g,p,q);int j=R(N);
        if(j==root||j==p||indesc(j,i))ok=0;else{int b=par[j];double lo=fmax(h[i],h[j]);if(h[b]<=lo)ok=0;else{double w=h[b]-lo;h[p]=lo+U()*w;repl(b,j,p);ch[p][0]=i;ch[p][1]=j;par[i]=par[j]=p;hr=log(w/old);}}}}
    else{lam=gam(n)/(tlen()+0.1);P=lprior();continue;}
    tr[mv]++;double L2=L,P2=P;if(ok){P2=lprior();L2=po?0:loglik();ok=log(U())<L2+P2-L-P+hr;}
    if(ok){L=L2;P=P2;ac[mv]++;}else{memcpy(par,sp,sizeof par);memcpy(ch,sc,sizeof ch);memcpy(h,sh,sizeof h);root=sr;}
  }
  fclose(o);for(int i=0;i<6;i++)fprintf(stderr,"%d:%.4f ",i,(double)ac[i]/(tr[i]+1));fprintf(stderr,"\n");return 0;}
