// Rangliste der besten Aufstellungen für windkanal.html (dort BEST). Sucht für 1 bis 10 Pacer und die drei Mindestabstände 12, 11 und 10 dm.
// Verfahren "MAP-Elites": Zu jeder Bauart (wie viele hinten, wie viele näher als 1 m) bleiben die besten, untereinander verschiedenen Aufstellungen. Neue entstehen,
// indem Pacer umgesetzt, verschoben oder nach hinten bzw. vorn gestellt werden. Grob gerechnet wird alles, fein nur das Beste, am Ende lang nachgemessen.
// Rechenkern wie windkanal-kern.c, aber mit AVX-512 (16 Zellen auf einmal).
//   gcc -O3 -march=native -ffast-math -mprefer-vector-width=512 -fopenmp -fsingle-precision-constant windkanal-rangliste.c -o rangliste -lm
//   ./rangliste 10 0.5 > rang.txt                  (Pacer höchstens, Rechenaufwand ab 5 Pacern)
//   ./rangliste 10 0.8 5 rang.txt > rang2.txt      (zweiter Lauf ab 5 Pacern, startet mit den Aufstellungen aus dem ersten)
// Die Liste in der App ist aus drei Läufen zusammengelegt und danach nach den Regeln von waehl() neu ausgewählt (6 Plätze nur vorn, 8 mit Pacern hinten).
// Ausgabe: v = nur vor dir, a = auch hinter dir | Mindestabstand in dm | Pacer | Prozent weniger Luftwiderstand | Plätze in dm [vor dir, rechts von dir] | extra = alle ab 1 m Abstand, außer der Reihe
#include <stdio.h>
#include <time.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <immintrin.h>
typedef float R; typedef __m512 V;
#define EX static
#define VL 16
typedef struct{int NX,NY,W,N;R*f,*g,*ux,*uy,*por,*fys;int*lk,nl;unsigned char*body;void*mem[9];}Z;static __thread Z*z_;
#define NX z_->NX
#define NY z_->NY
#define W z_->W
#define N z_->N
#define f z_->f
#define g z_->g
#define ux z_->ux
#define uy z_->uy
#define por z_->por
#define fys z_->fys
#define lk z_->lk
#define nl z_->nl
#define body z_->body
static void*al(unsigned long n){void*p=aligned_alloc(64,(n+127)&~63ul);memset(p,0,(n+127)&~63ul);return p;}
static const int CX[9]={0,1,0,-1,0,1,-1,-1,1},CY[9]={0,0,1,0,-1,1,1,-1,-1},OPP[9]={0,3,4,1,2,7,8,5,6};
// Gitter mit einer Randspalte links und rechts (Seiten periodisch); Zeilenbreite W durch 4 teilbar
EX int setup(int nx,int ny){NX=nx;NY=ny;W=(nx+2+15)&~15;N=W*NY;f=al(9*N*4);g=al(9*N*4);ux=al(NX*NY*4);uy=al(NX*NY*4);por=al(N*4);fys=al(16*4);lk=al(NX*NY*4*3*2);body=al(NX*NY);return W;}
static const R WT[9]={4.f/9,1.f/9,1.f/9,1.f/9,1.f/9,1.f/36,1.f/36,1.f/36,1.f/36};
static inline R feq(int i,R r,R u,R v){R c=3*(CX[i]*u+CY[i]*v);return WT[i]*r*(1+c+.5f*c*c-1.5f*(u*u+v*v));}
// Start aus einem Geschwindigkeitsfeld (Gleichgewicht), liegt in ux, uy
EX void start(){for(int y=0;y<NY;y++)for(int x=0;x<NX;x++){R u=ux[y*NX+x],v=uy[y*NX+x];for(int i=0;i<9;i++)f[i*N+y*W+x+1]=feq(i,1,u,v);}}
// Nachbarschaften Luft-Körper aus body aufbauen
EX int links(){nl=0;for(int y=0;y<NY;y++)for(int x=0;x<NX;x++){if(body[y*NX+x])continue;for(int i=1;i<9;i++){int yn=y+CY[i];if(yn<0||yn>=NY)continue;int xn=(x+CX[i]+NX)%NX,b=body[yn*NX+xn];if(b){lk[nl*3]=i*N+y*W+x+1;lk[nl*3+1]=OPP[i]*N+yn*W+x+1+CX[i];lk[nl*3+2]=b*16+i;nl++;}}}return nl;}
#define S(x) _mm512_set1_ps(x)
#define A_ _mm512_add_ps
#define B_ _mm512_sub_ps
#define M_ _mm512_mul_ps
#define D_ _mm512_div_ps
EX void run(int n,R U,R nu,R cs,R lam,R mu){
 const R tau0=.5f+3*nu;const V T0=S(tau0),T02=S(tau0*tau0),SM=S(18*1.41421356f*cs*cs),H=S(.5f),ONE=S(1),TH=S(3),X5=S(1.5f),LAM=S(lam),MU=S(mu),UU=S(U),N9=S(1.f/9),N36=S(1.f/36),FO=S(4);
 for(int st=0;st<n;st++){
  // Ränder: Einlass oben, Auslass unten, Seiten periodisch
  for(int i=0;i<9;i++){R*q=f+i*N,e=feq(i,1,0,U);for(int x=0;x<W;x++){q[x]=e;q[(NY-1)*W+x]=q[(NY-2)*W+x];}for(int y=0;y<NY;y++){q[y*W]=q[y*W+NX];q[y*W+NX+1]=q[y*W+1];}}
  // Rückprall: Was in den Körper fliegt, kommt umgekehrt zurück. Dafür steht es in der Körperzelle bereit. Kraft = doppelter Impuls.
  for(int k=0;k<nl;k++){R w=f[lk[k*3]];int z=lk[k*3+2];f[lk[k*3+1]]=w;fys[z>>4]+=2*w*CY[z&15];}
  for(int y=1;y<NY-1;y++){
   const R*p=f+y*W;R*q=g+y*W;
   for(int x=1;x<=NX;x+=VL){
#define L(i) _mm512_loadu_ps(p+(i)*N+x-CX[i]-CY[i]*W)
    V f0=L(0),f1=L(1),f2=L(2),f3=L(3),f4=L(4),f5=L(5),f6=L(6),f7=L(7),f8=L(8);
    V a57=A_(f5,f7),a68=A_(f6,f8),r=A_(A_(A_(f0,A_(f1,f3)),A_(f2,f4)),A_(a57,a68)),ir=D_(ONE,r);
    V d57=B_(f5,f7),d68=B_(f6,f8),u=M_(A_(B_(f1,f3),B_(d57,d68)),ir),v=M_(A_(B_(f2,f4),A_(d57,d68)),ir);
    if(st==n-1){_mm512_storeu_ps(ux+y*NX+x-1,u);_mm512_storeu_ps(uy+y*NX+x-1,v);}
    // Spannung aus dem Nichtgleichgewicht: zweite Momente minus r*(1/3 + u*u) usw.
    V xx=A_(A_(f1,f3),A_(a57,a68)),yy=A_(A_(f2,f4),A_(a57,a68)),xy=B_(a57,a68),r3=M_(r,S(1.f/3)),ru=M_(r,u);
    xx=B_(B_(xx,r3),M_(ru,u));yy=B_(B_(yy,r3),M_(M_(r,v),v));xy=B_(xy,M_(ru,v));
    V Q=A_(A_(M_(xx,xx),M_(yy,yy)),M_(S(2),M_(xy,xy)));
    V tau=M_(H,A_(T0,_mm512_sqrt_ps(A_(T02,M_(SM,M_(_mm512_sqrt_ps(Q),ir)))))),om=D_(ONE,tau),pd=_mm512_loadu_ps(por+y*W+x);
    V u2=B_(u,M_(M_(tau,A_(LAM,pd)),u)),v2=B_(A_(v,M_(M_(tau,LAM),B_(UU,v))),M_(M_(tau,pd),v));
    V vs=B_(ONE,M_(X5,A_(M_(u2,u2),M_(v2,v2)))),a=M_(TH,u2),b=M_(TH,v2),c=A_(a,b),d=B_(b,a),rr=M_(om,A_(r,M_(M_(tau,MU),B_(ONE,r)))),r9=M_(rr,N9),r36=M_(rr,N36),k1=B_(ONE,om);
    V ea=A_(vs,M_(H,M_(a,a))),eb=A_(vs,M_(H,M_(b,b))),ec=A_(vs,M_(H,M_(c,c))),ed=A_(vs,M_(H,M_(d,d)));
#define O(i,val) _mm512_storeu_ps(q+(i)*N+x,val)
    O(0,A_(M_(k1,f0),M_(M_(FO,r9),vs)));O(1,A_(M_(k1,f1),M_(r9,A_(ea,a))));O(3,A_(M_(k1,f3),M_(r9,B_(ea,a))));O(2,A_(M_(k1,f2),M_(r9,A_(eb,b))));O(4,A_(M_(k1,f4),M_(r9,B_(eb,b))));
    O(5,A_(M_(k1,f5),M_(r36,A_(ec,c))));O(7,A_(M_(k1,f7),M_(r36,B_(ec,c))));O(6,A_(M_(k1,f6),M_(r36,A_(ed,d))));O(8,A_(M_(k1,f8),M_(r36,B_(ed,d))));}}
  R*t=f;f=g;g=t;}
 // für die Anzeige: Randzeilen füllen, in Körpern steht die Luft
 for(int x=0;x<NX;x++){ux[x]=0;uy[x]=U;ux[(NY-1)*NX+x]=ux[(NY-2)*NX+x];uy[(NY-1)*NX+x]=uy[(NY-2)*NX+x];}
 for(int k=0;k<NX*NY;k++)if(body[k])ux[k]=uy[k]=0;
}
// frei gewordene Zelle: ruhende Luft
EX void still(int x,int y){for(int i=0;i<9;i++)f[i*N+y*W+x+1]=WT[i];}

#undef S
#undef L
#undef O
static Z*neu(int nx,int ny){Z*q=calloc(1,sizeof(Z)),*o=z_;z_=q;setup(nx,ny);z_=o;return q;}
#undef NX
#undef NY
#undef W
#undef N
#undef f
#undef g
#undef ux
#undef uy
#undef por
#undef fys
#undef lk
#undef nl
#undef body
static void koerper(const double(*L)[3],int n,double a,double b){Z*s=z_;memset(s->body,0,s->NX*s->NY);memset(s->por,0,4*s->N);for(int q=0;q<n;q++)for(int y=(int)floor(L[q][1]-b);y<=(int)ceil(L[q][1]+b);y++)for(int x=(int)floor(L[q][0]-a);x<=(int)ceil(L[q][0]+a);x++){if(y<1||y>s->NY-2)continue;double dx=(x-L[q][0])/a,dy=(y-L[q][1])/b;int xx=((x%s->NX)+s->NX)%s->NX;if(dx*dx+dy*dy<=1){if(L[q][2])s->por[y*s->W+xx+1]=L[q][2];else s->body[y*s->NX+xx]=q+1;}}}
// Wert wie in der App: grob 700 Schritte, fein weitere 1200 (Ausschnitt 184 Zeilen, oben 90 oder 140)
static double schnell(int big,int top,int n,const int(*q)[2],int fein){static __thread Z*C[4],*F[4];int ix=big*2+(top>90),nx=big?160:128,ny=top+94+(top==90&&0);ny=(ny+3)&~3;if(!C[ix]){C[ix]=neu(nx/2,ny/2);F[ix]=neu(nx,ny);}
 double K[12][3],k[12][3];for(int i=0;i<=n;i++){double a=i?q[i-1][0]:0,w=i?q[i-1][1]:0;int h=i&&a<=-3;K[i][0]=nx/2+w/.3;K[i][1]=top-a/.3;K[i][2]=h?.03:0;k[i][0]=K[i][0]/2;k[i][1]=K[i][1]/2;k[i][2]=h?.0625:0;}
 Z*c=C[ix];z_=c;koerper(k,n+1,3.75,.125/.06);for(int i=0;i<c->NX*c->NY;i++){c->ux[i]=0;c->uy[i]=c->body[i]?0:.1f;}start();links();run(600,.1f,.00625f,.16f,.00104f,.48f);memset(c->fys,0,64);run(100,.1f,.00625f,.16f,.00104f,.48f);
 if(!fein)return 100*(1-c->fys[1]/100/(big?0.0503024328989932:0.05029469033331829));
 Z*s=F[ix];z_=s;koerper(K,n+1,7.5,.125/.03);for(int y=0;y<s->NY;y++)for(int x=0;x<s->NX;x++){int m=(y>>1)*c->NX+(x>>1);s->ux[y*s->NX+x]=c->ux[m];s->uy[y*s->NX+x]=c->uy[m];}start();links();run(fein==2?2200:1100,.1f,.0125f,.16f,.00052f,.24f);int T=fein==2?400:100;memset(s->fys,0,64);run(T,.1f,.0125f,.16f,.00052f,.24f);
 return 100*(1-s->fys[1]/T/(big?0.09839786912511486:0.09838074913626746));}
#undef A_
#undef B_
#undef M_
#undef D_
#undef EX
#define A 7.5
#define BB (0.125/0.03)
typedef struct{int n;int q[10][2];}Set; static int G=12; 
static int FB=0;static int rand_(int f,int w){return f>(FB?36:21)||f<-24||abs(w)>14;}
static int pair(int a,int b,int c,int d){int l=abs(a-c),w=abs(b-d);int g=w<3?G:w<5?5:w<6?3:0;return l>=g&&!(w/.3<2*A+1&&l/.3<2*BB+1);}
static int okq(const Set*s,int i,const int*done,int nd){if(rand_(s->q[i][0],s->q[i][1])||!pair(0,0,s->q[i][0],s->q[i][1]))return 0;for(int k=0;k<nd;k++)if(done[k]!=i&&!pair(s->q[i][0],s->q[i][1],s->q[done[k]][0],s->q[done[k]][1]))return 0;return 1;}
static int okall(const Set*s){int all[10];for(int i=0;i<s->n;i++)all[i]=i;for(int i=0;i<s->n;i++)if(!okq(s,i,all,s->n))return 0;return 1;}
static int tidy(Set*s,int first){int ord[10],n=s->n,d[10],nd=0;for(int i=0;i<n;i++)ord[i]=i;for(int i=1;i<n;i++)for(int j=i;j>0;j--){int a=ord[j-1],b=ord[j];int ka=a==first?-1:abs(s->q[a][0]),kb=b==first?-1:abs(s->q[b][0]);if(kb<ka){ord[j-1]=b;ord[j]=a;}}
 for(int o=0;o<n;o++){int i=ord[o];if(!okq(s,i,d,nd)){if(i==first)return 0;int p0=s->q[i][0],p1=s->q[i][1],sg=p0>=0?1:-1,b0=0,b1=0;double bc=1e9;for(int a=-10;a<=24;a++)for(int w=-6;w<=6;w++){double c=abs(a)+3*abs(w)+(a<0?.5:0);if(c>=bc||(p0&&(p0+sg*a)*sg<=0))continue;s->q[i][0]=p0+sg*a;s->q[i][1]=p1+w;if(okq(s,i,d,nd)){bc=c;b0=p0+sg*a;b1=p1+w;}}if(bc>1e8)return 0;s->q[i][0]=b0;s->q[i][1]=b1;}d[nd++]=i;}return 1;}
static double ev(const Set*s,int mode){int t=90;for(int i=0;i<s->n;i++)if(s->q[i][0]>21)t=140;return schnell(FB,t,s->n,s->q,mode);}
typedef struct{Set s;double c,v;}E;
static int ce(const void*a,const void*b){double x=((const E*)a)->c,y=((const E*)b)->c;return x<y?1:x>y?-1:0;}
static int fe(const void*a,const void*b){double x=((const E*)a)->v,y=((const E*)b)->v;return x<y?1:x>y?-1:0;}
static void s1(Set*s){for(int i=0;i<s->n;i++)for(int j=i+1;j<s->n;j++)if(s->q[j][0]>s->q[i][0]||(s->q[j][0]==s->q[i][0]&&s->q[j][1]<s->q[i][1])){int a=s->q[i][0],b=s->q[i][1];s->q[i][0]=s->q[j][0];s->q[i][1]=s->q[j][1];s->q[j][0]=a;s->q[j][1]=b;}}
static void norm(Set*s){Set m;memset(&m,0,sizeof m);m.n=s->n;for(int i=0;i<s->n;i++){m.q[i][0]=s->q[i][0];m.q[i][1]=-s->q[i][1];}s1(s);s1(&m);if(memcmp(m.q,s->q,8*s->n)>0)*s=m;}
static int uniq(E*C,int m){int o=0;for(int i=0;i<m;i++){int d=0;for(int j=0;j<o&&!d;j++)d=!memcmp(C[i].s.q,C[j].s.q,8*C[i].s.n);if(!d)C[o++]=C[i];}return o;}
static int back;
// ---- Rangliste verschiedener Aufstellungen ("MAP-Elites") ----
// Fächer nach Bauart: Pacer hinten (h), wie viele vorn und hinten näher als 1 m stehen (0, 1, 2+). In jedem Fach bleiben die 6 (nur vorn: 12) besten, untereinander verschiedenen Aufstellungen.
// Neue Kandidaten entstehen aus den besten: umsetzen, verschieben, nach hinten oder vorn stellen. So lernt jede Bauart von den anderen.
typedef struct{E e[12];int m;}Fach;static Fach A_[11][3][99],*AR;static E PO[3][40000];static int np;static E*PL;
static double DN[11]={0,2.5,6,8,10.5,13,13,16,16,16,16};
static int hin(const Set*s){int h=0;for(int i=0;i<s->n;i++)h+=s->q[i][0]<0;return h;}
static int nah(const Set*s,int z){int k=0;for(int i=0;i<s->n;i++)k+=z>0?s->q[i][0]>=0&&s->q[i][0]<10:s->q[i][0]<0&&s->q[i][0]>-10;return k;}
static int fach(const Set*s){int f=nah(s,1),b=nah(s,-1);int h=hin(s);return h*9+(f>2?2:f)*3+(b>2?2:b);}
static double dist1(const Set*a,const Set*b,int sg){int n=a->n;static double d[1024];double c[10][10];for(int i=0;i<n;i++)for(int j=0;j<n;j++){double x=hypot(a->q[i][0]-b->q[j][0],a->q[i][1]-sg*b->q[j][1]);c[i][j]=x>6?6:x;}for(int k=0;k<1<<n;k++)d[k]=1e9;d[0]=0;for(int k=0;k<(1<<n)-1;k++){if(d[k]>1e8)continue;int i=__builtin_popcount(k);for(int j=0;j<n;j++)if(!(k>>j&1)&&d[k]+c[i][j]<d[k|1<<j])d[k|1<<j]=d[k]+c[i][j];}return d[(1<<n)-1];}
static double dist(const Set*a,const Set*b){double x=dist1(a,b,1),y=dist1(a,b,-1);return x<y?x:y;}
static unsigned long HT[1<<19];static int neu_(const Set*s){unsigned long h=1469598103934665603ul;for(int i=0;i<s->n;i++){h=(h^(unsigned)(s->q[i][0]+64))*1099511628211ul;h=(h^(unsigned)(s->q[i][1]+64))*1099511628211ul;}h^=h>>29;if(!h)h=1;for(unsigned k=h&((1<<19)-1);;k=(k+1)&((1<<19)-1)){if(HT[k]==h)return 0;if(!HT[k]){HT[k]=h;return 1;}}}
static void rein(const E*x){int f=fach(&x->s),K=f<9?12:6;Fach*F=AR+f;double D=DN[x->s.n]*.7;int w=-1;for(int i=0;i<F->m;i++)if(dist(&F->e[i].s,&x->s)<D){if(F->e[i].c>=x->c)return;w=i;break;}
 if(w<0){if(F->m<K)w=F->m++;else{if(F->e[K-1].c>=x->c)return;w=K-1;}}F->e[w]=*x;qsort(F->e,F->m,sizeof(E),ce);}
static unsigned SD=4711;
#define RR(n) (rand_r(&SD)%(n))
static const E*waehle(int nurvorn){int b=-1;double bv=-1e9;if(nurvorn){int k[3],m=0;for(int i=0;i<3;i++)if(AR[i*3].m)k[m++]=i*3;if(!m)return 0;b=k[RR(m)];}else for(int t=0;t<3;t++){int k,z=0;do k=RR(99);while(!AR[k].m&&z++<2000);if(RR(10)<1){k=k/9*9;}if(AR[k].m&&AR[k].e[0].c>bv){bv=AR[k].e[0].c;b=k;}}if(b<0)return 0;int m=AR[b].m,i=RR(m),j=RR(m);return AR[b].e+(i<j?i:j);}
static int mut(const Set*b,Set*o,int nurvorn){*o=*b;int n=b->n,j=RR(n),r=RR(100);
 if(r<42||(r>=85&&nurvorn)){int v=nurvorn||b->q[j][0]>0;if(RR(8)==0){static const int P[4][2]={{5,3},{5,-3},{12,0},{12,-1}};int*q=(int*)P[RR(4)];o->q[j][0]=v?q[0]:-q[0];o->q[j][1]=q[1];if(q[0]==12)o->q[j][0]=v?G:-G;}else{o->q[j][0]=v?4+RR(18):-(3+RR(16));o->q[j][1]=RR(29)-14;}}
 else if(r<75){int st=1+RR(2);o->q[j][0]+=st*(RR(3)-1);o->q[j][1]+=st*(RR(3)-1);}
 else if(r<85){int v=RR(2),a=RR(3)-1,w=RR(3)-1;for(int i=0;i<n;i++)if((o->q[i][0]>0)==v){o->q[i][0]+=a;o->q[i][1]+=w;}}
 else{o->q[j][0]=o->q[j][0]>0?-(3+RR(14)):4+RR(18);o->q[j][1]=RR(25)-12;}
 if(!okall(o)&&(!okq(o,j,0,0)||!tidy(o,j)||!okall(o)))return 0;if(nurvorn&&hin(o))return 0;for(int i=0;i<n;i++)if(abs(o->q[i][0])<3||(o->q[i][0]>0&&o->q[i][0]<4))return 0;norm(o);return 1;}
static int waehl(E*P,int m,int n,int nv,int K,E*o){int k=0;double top=-1;double cut=n==1?25:n==2?16:12;static E dum;(void)dum;for(int i=0;i<m&&k<K;i++){if(nv&&hin(&P[i].s))continue;if(top<0)top=P[i].v;if(P[i].v<top-cut)break;int h=hin(&P[i].s),gl=0,ok=1;for(int j=0;j<k&&ok;j++)if(hin(&o[j].s)==h){gl++;ok=dist(&o[j].s,&P[i].s)>=DN[n];}if(!ok||(!nv&&gl>=3))continue;o[k++]=P[i];}
 return k;}
// Startpunkte aus einer früheren Ausgabe dieses Programms (gleiches Zeilenformat)
static Set SA[4000];static int SG[4000],ns=0;
static void saat(const char*d){FILE*f=fopen(d,"r");char z[4096];while(f&&ns<4000&&fgets(z,sizeof z,f)){char a;int g,n,p;double v;if(sscanf(z," %c %d %d %lf %n",&a,&g,&n,&v,&p)<4||n<1||n>10)continue;for(char*t=z+p;*t;t++)if(*t=='['||*t==']'||*t==',')*t=' ';char*t=z+p;Set s;memset(&s,0,sizeof s);s.n=n;for(int i=0;i<n;i++){s.q[i][0]=strtol(t,&t,10);s.q[i][1]=strtol(t,&t,10);}SG[ns]=g;SA[ns++]=s;}if(f)fclose(f);}
static int inPool(const Set*s){for(int i=0;i<np;i++)if(!memcmp(PL[i].s.q,s->q,8*s->n))return 1;return 0;}
int main(int c,char**av){back=1;FB=0;int n1=atoi(av[1]);double fak0=atof(av[2]),faktor=1;int n0=c>3?atoi(av[3]):1;if(c>4)saat(av[4]);long zahl=0;struct timespec t0,t1;clock_gettime(0,&t0);static E B[4096];static const int GG[3]={12,11,10};static const int BUD[11]={0,0,2500,4000,5500,6500,7000,7000,7000,7000,7000};
 for(int n=n0;n<=n1;n++){memset(HT,0,sizeof HT);np=0;faktor=n<=4?1:fak0;PL=PO[0];
  for(int g=0;g<3;g++){G=GG[g];AR=A_[n][g];
   if(g)memcpy(AR,A_[n][g-1],sizeof A_[0][0]);      // was mit mehr Abstand erlaubt war, bleibt erlaubt, der Wert ist derselbe
   int m=0;
   #define AUS() do{zahl+=m;_Pragma("omp parallel for schedule(dynamic)")for(int i=0;i<m;i++)B[i].c=ev(&B[i].s,0);for(int i=0;i<m;i++)rein(B+i);m=0;}while(0)
   for(int i=0;i<ns;i++)if(SA[i].n==n&&SG[i]>=G){Set s=SA[i];if(!okall(&s))continue;norm(&s);if(neu_(&s))B[m++].s=s;}AUS();
   if(n==1){for(int a=-24;a<=21;a++)for(int x=0;x<=14;x++){Set s;memset(&s,0,sizeof s);s.n=1;s.q[0][0]=a;s.q[0][1]=x;if(abs(a)<3||!okall(&s))continue;norm(&s);if(neu_(&s))B[m++].s=s;}AUS();}
   else{Fach*V=A_[n-1][g];int tot=0;for(int k=0;k<99;k++)for(int i=0;i<V[k].m&&i<3;i++)tot++;int je=faktor*(g?200:900)/(tot?tot:1)+1;for(int k=0;k<99;k++)for(int i=0;i<V[k].m&&i<3;i++)for(int z=0,y=0;z<je&&y<200;y++){Set s=V[k].e[i].s;s.n=n;int v=k<9?RR(3)>0:RR(2);s.q[n-1][0]=v?4+RR(18):-(3+RR(14));s.q[n-1][1]=RR(29)-14;if(RR(3)==0){s.q[n-1][0]=v?(RR(2)?5:G):-5;s.q[n-1][1]=s.q[n-1][0]==G?0:RR(2)?3:-3;}if(!okall(&s)&&(!tidy(&s,n-1)||!okall(&s)))continue;int sch=0;for(int q=0;q<n;q++)sch|=abs(s.q[q][0])<3||(s.q[q][0]>0&&s.q[q][0]<4);if(sch)continue;norm(&s);if(!neu_(&s))continue;B[m++].s=s;z++;if(m==4000)AUS();}AUS();
    int bud=faktor*BUD[n]*(g?.7:1);for(int d=0,leer=0;d<bud&&leer<400;){for(int t=0;t<400&&m<96;t++){int nv=RR(100)<35;const E*e=waehle(nv);if(!e)continue;Set o;if(mut(&e->s,&o,nv)&&neu_(&o))B[m++].s=o;}if(!m){leer++;continue;}d+=m;AUS();}}
   // Fein rechnen: die besten je Fach, dann die gewählten Varianten um 10 cm nachstellen
   static E Q[4096];int q=0;for(int k=0;k<99;k++)for(int i=0;i<AR[k].m&&i<(k<9?10:k%9==0?4:3);i++)Q[q++]=AR[k].e[i];qsort(Q,q,sizeof(E),ce);double top=Q[0].c;int qq=0;for(int i=0;i<q;i++){int k=fach(&Q[i].s);if((Q[i].c<top-16&&k>=9&&k%9)||inPool(&Q[i].s))continue;Q[qq++]=Q[i];if(qq>=200)break;}q=qq;
   #pragma omp parallel for schedule(dynamic)
   for(int i=0;i<q;i++)Q[i].v=ev(&Q[i].s,1);
   for(int i=0;i<q;i++)PL[np++]=Q[i];
   for(int r=0;r<3;r++){qsort(PL,np,sizeof(E),fe);static E O[32],Z[4096];static int zu[4096];int k=waehl(PL,np,n,1,8,O);k+=waehl(PL,np,n,0,11,O+k);int z=0;for(int a=0;a<k;a++){int d=0;for(int b=0;b<a;b++)d|=!memcmp(O[a].s.q,O[b].s.q,8*n);if(d)continue;for(int j=0;j<n;j++)for(int da=-1;da<=1;da++)for(int dx=-1;dx<=1;dx++){if(!da&&!dx)continue;Set s=O[a].s;s.q[j][0]+=da;s.q[j][1]+=dx;if(abs(s.q[j][0])<3||(s.q[j][0]>0&&s.q[j][0]<4)||!okall(&s))continue;norm(&s);if(inPool(&s))continue;zu[z]=a;Z[z++].s=s;if(z>=4000)break;}}
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<z;i++)Z[i].c=ev(&Z[i].s,0);
    q=0;for(int a=0;a<k;a++)for(int t=0;t<5;t++){int b=-1;for(int i=0;i<z;i++)if(zu[i]==a&&(b<0||Z[i].c>Z[b].c))b=i;if(b<0||Z[b].c<-50)break;int d=0;for(int i=0;i<q;i++)d|=!memcmp(Q[i].s.q,Z[b].s.q,8*n);if(!d)Q[q++]=Z[b];Z[b].c=-99;}
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<q;i++)Q[i].v=ev(&Q[i].s,1);
    double alt=0,ne=0;for(int a=0;a<k;a++)alt+=O[a].v;for(int i=0;i<q&&np<39000;i++)PL[np++]=Q[i];qsort(PL,np,sizeof(E),fe);k=waehl(PL,np,n,1,8,O);k+=waehl(PL,np,n,0,11,O+k);for(int a=0;a<k;a++)ne+=O[a].v;if(ne<alt+.1*k)break;}
   for(int nv=1;nv>=0;nv--){static E O[32];qsort(PL,np,sizeof(E),fe);int k=waehl(PL,np,n,nv,nv?8:11,O);
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<k;i++)O[i].v=ev(&O[i].s,2);
    qsort(O,k,sizeof(E),fe);for(int i=0;i<k;i++){printf("%s %d %d %.1f [",nv?"v":"a",G,n,O[i].v);for(int j=0;j<n;j++)printf("%s[%d,%d]",j?",":"",O[i].s.q[j][0],O[i].s.q[j][1]);printf("]\n");}
    // Hält keine davon überall 1 m Abstand zu dir, kommt die beste solche Aufstellung als Extra dazu
    int d=0;for(int i=0;i<k;i++)d|=!nah(&O[i].s,1)&&!nah(&O[i].s,-1);for(int i=0;i<np&&!d;i++){const Set*s=&PL[i].s;if(nah(s,1)||nah(s,-1)||(nv&&hin(s)))continue;d=1;printf("%s %d %d %.1f [",nv?"v":"a",G,n,ev(s,2));for(int j=0;j<n;j++)printf("%s[%d,%d]",j?",":"",s->q[j][0],s->q[j][1]);printf("] extra\n");}}
   clock_gettime(0,&t1);zahl+=0;fprintf(stderr,"n=%d G=%d fertig nach %ld s, %d fein, %ld grob gesamt\n",n,G,(long)(t1.tv_sec-t0.tv_sec),np,zahl);fflush(stdout);}
 }}
