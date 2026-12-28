// Rechenkern der Draufsicht in windkanal.html (dort als KERN in Base64 eingebettet).
// Gleiches Verfahren wie createSim dort (Lattice-Boltzmann D2Q9, Smagorinsky, Ausgleich lam/mu für die dritte Dimension, Bremsfeld für Läufer hinter dir),
// aber vier Zellen auf einmal und in einfacher Genauigkeit. Gegen createSim geprüft: Prozentwerte auf 0,02 Punkte gleich.
// Gespeichert wird der Zustand nach dem Stoß. Je Schritt: Rückprall an den Körpern eintragen, Ränder, dann holen und stoßen in einem Durchgang.
// Übersetzen:
//   clang --target=wasm32 -O3 -msimd128 -mbulk-memory -ffast-math -nostdlib -fvisibility=hidden -Wl,--no-entry,--export-dynamic,--strip-all -o kern.wasm windkanal-kern.c
//   base64 -w0 kern.wasm
#include <wasm_simd128.h>
typedef float R; typedef v128_t V;
#define EX __attribute__((visibility("default")))
extern unsigned char __heap_base; static unsigned long top_=0;
static int NX,NY,W,N; static R *f,*g,*ux,*uy,*por,*fys; static int *lk,nl; static unsigned char*body;
static const int CX[9]={0,1,0,-1,0,1,-1,-1,1},CY[9]={0,0,1,0,-1,1,1,-1,-1},OPP[9]={0,3,4,1,2,7,8,5,6};
static void*al(unsigned long n){if(!top_)top_=((unsigned long)&__heap_base+63)&~63ul;void*p=(void*)top_;top_=(top_+n+63)&~63ul;unsigned long need=(top_+65535)>>16,have=__builtin_wasm_memory_size(0);if(need>have&&__builtin_wasm_memory_grow(0,need-have)==(unsigned long)-1)__builtin_trap();return p;}
// Gitter mit einer Randspalte links und rechts (Seiten periodisch); Zeilenbreite W durch 4 teilbar
EX int setup(int nx,int ny){top_=0;NX=nx;NY=ny;W=(nx+2+3)&~3;N=W*NY;f=al(9*N*4);g=al(9*N*4);ux=al(NX*NY*4);uy=al(NX*NY*4);por=al(N*4);fys=al(16*4);lk=al(NX*NY*4*3*2);body=al(NX*NY);return W;}
EX R*pux(){return ux;} EX R*puy(){return uy;} EX R*ppor(){return por;} EX R*pfy(){return fys;} EX unsigned char*pbody(){return body;}
static const R WT[9]={4.f/9,1.f/9,1.f/9,1.f/9,1.f/9,1.f/36,1.f/36,1.f/36,1.f/36};
static inline R feq(int i,R r,R u,R v){R c=3*(CX[i]*u+CY[i]*v);return WT[i]*r*(1+c+.5f*c*c-1.5f*(u*u+v*v));}
// Start aus einem Geschwindigkeitsfeld (Gleichgewicht), liegt in ux, uy
EX void start(){for(int y=0;y<NY;y++)for(int x=0;x<NX;x++){R u=ux[y*NX+x],v=uy[y*NX+x];for(int i=0;i<9;i++)f[i*N+y*W+x+1]=feq(i,1,u,v);}}
// Nachbarschaften Luft-Körper aus body aufbauen
EX int links(){nl=0;for(int y=0;y<NY;y++)for(int x=0;x<NX;x++){if(body[y*NX+x])continue;for(int i=1;i<9;i++){int yn=y+CY[i];if(yn<0||yn>=NY)continue;int xn=(x+CX[i]+NX)%NX,b=body[yn*NX+xn];if(b){lk[nl*3]=i*N+y*W+x+1;lk[nl*3+1]=OPP[i]*N+yn*W+x+1+CX[i];lk[nl*3+2]=b*16+i;nl++;}}}return nl;}
#define S(x) wasm_f32x4_splat(x)
#define A_ wasm_f32x4_add
#define B_ wasm_f32x4_sub
#define M_ wasm_f32x4_mul
#define D_ wasm_f32x4_div
EX void run(int n,R U,R nu,R cs,R lam,R mu){
 const R tau0=.5f+3*nu;const V T0=S(tau0),T02=S(tau0*tau0),SM=S(18*1.41421356f*cs*cs),H=S(.5f),ONE=S(1),TH=S(3),X5=S(1.5f),LAM=S(lam),MU=S(mu),UU=S(U),N9=S(1.f/9),N36=S(1.f/36),FO=S(4);
 for(int st=0;st<n;st++){
  // Ränder: Einlass oben, Auslass unten, Seiten periodisch
  for(int i=0;i<9;i++){R*q=f+i*N,e=feq(i,1,0,U);for(int x=0;x<W;x++){q[x]=e;q[(NY-1)*W+x]=q[(NY-2)*W+x];}for(int y=0;y<NY;y++){q[y*W]=q[y*W+NX];q[y*W+NX+1]=q[y*W+1];}}
  // Rückprall: Was in den Körper fliegt, kommt umgekehrt zurück. Dafür steht es in der Körperzelle bereit. Kraft = doppelter Impuls.
  for(int k=0;k<nl;k++){R w=f[lk[k*3]];int z=lk[k*3+2];f[lk[k*3+1]]=w;fys[z>>4]+=2*w*CY[z&15];}
  for(int y=1;y<NY-1;y++){
   const R*p=f+y*W;R*q=g+y*W;
   for(int x=1;x<=NX;x+=4){
#define L(i) wasm_v128_load(p+(i)*N+x-CX[i]-CY[i]*W)
    V f0=L(0),f1=L(1),f2=L(2),f3=L(3),f4=L(4),f5=L(5),f6=L(6),f7=L(7),f8=L(8);
    V a57=A_(f5,f7),a68=A_(f6,f8),r=A_(A_(A_(f0,A_(f1,f3)),A_(f2,f4)),A_(a57,a68)),ir=D_(ONE,r);
    V d57=B_(f5,f7),d68=B_(f6,f8),u=M_(A_(B_(f1,f3),B_(d57,d68)),ir),v=M_(A_(B_(f2,f4),A_(d57,d68)),ir);
    if(st==n-1){wasm_v128_store(ux+y*NX+x-1,u);wasm_v128_store(uy+y*NX+x-1,v);}
    // Spannung aus dem Nichtgleichgewicht: zweite Momente minus r*(1/3 + u*u) usw.
    V xx=A_(A_(f1,f3),A_(a57,a68)),yy=A_(A_(f2,f4),A_(a57,a68)),xy=B_(a57,a68),r3=M_(r,S(1.f/3)),ru=M_(r,u);
    xx=B_(B_(xx,r3),M_(ru,u));yy=B_(B_(yy,r3),M_(M_(r,v),v));xy=B_(xy,M_(ru,v));
    V Q=A_(A_(M_(xx,xx),M_(yy,yy)),M_(S(2),M_(xy,xy)));
    V tau=M_(H,A_(T0,wasm_f32x4_sqrt(A_(T02,M_(SM,M_(wasm_f32x4_sqrt(Q),ir)))))),om=D_(ONE,tau),pd=wasm_v128_load(por+y*W+x);
    V u2=B_(u,M_(M_(tau,A_(LAM,pd)),u)),v2=B_(A_(v,M_(M_(tau,LAM),B_(UU,v))),M_(M_(tau,pd),v));
    V vs=B_(ONE,M_(X5,A_(M_(u2,u2),M_(v2,v2)))),a=M_(TH,u2),b=M_(TH,v2),c=A_(a,b),d=B_(b,a),rr=M_(om,A_(r,M_(M_(tau,MU),B_(ONE,r)))),r9=M_(rr,N9),r36=M_(rr,N36),k1=B_(ONE,om);
    V ea=A_(vs,M_(H,M_(a,a))),eb=A_(vs,M_(H,M_(b,b))),ec=A_(vs,M_(H,M_(c,c))),ed=A_(vs,M_(H,M_(d,d)));
#define O(i,val) wasm_v128_store(q+(i)*N+x,val)
    O(0,A_(M_(k1,f0),M_(M_(FO,r9),vs)));O(1,A_(M_(k1,f1),M_(r9,A_(ea,a))));O(3,A_(M_(k1,f3),M_(r9,B_(ea,a))));O(2,A_(M_(k1,f2),M_(r9,A_(eb,b))));O(4,A_(M_(k1,f4),M_(r9,B_(eb,b))));
    O(5,A_(M_(k1,f5),M_(r36,A_(ec,c))));O(7,A_(M_(k1,f7),M_(r36,B_(ec,c))));O(6,A_(M_(k1,f6),M_(r36,A_(ed,d))));O(8,A_(M_(k1,f8),M_(r36,B_(ed,d))));}}
  R*t=f;f=g;g=t;}
 // für die Anzeige: Randzeilen füllen, in Körpern steht die Luft
 for(int x=0;x<NX;x++){ux[x]=0;uy[x]=U;ux[(NY-1)*NX+x]=ux[(NY-2)*NX+x];uy[(NY-1)*NX+x]=uy[(NY-2)*NX+x];}
 for(int k=0;k<NX*NY;k++)if(body[k])ux[k]=uy[k]=0;
}
// frei gewordene Zelle: ruhende Luft
EX void still(int x,int y){for(int i=0;i<9;i++)f[i*N+y*W+x+1]=WT[i];}
