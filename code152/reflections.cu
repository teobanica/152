// Enumerate all ordered pairs of nonzero allowed modes at listed squarefree N.
// Input axes must have the same support, and both outputs must cover it.
// Filter x^2 = y^2 (mod N). Verify the reflected mate coordinate by coordinate.
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
struct Mode {int u,v,mask;};
static void ok(cudaError_t e){
 if(e!=cudaSuccess){fprintf(stderr,"%s\n",cudaGetErrorString(e));exit(1);}
}
__constant__ int prime[5];
__global__ void inspect(const Mode *a, int m, int n, int nf, unsigned *c){
 int i=blockIdx.x, j=blockIdx.y*blockDim.x+threadIdx.x;
 if(j>=m)return;
 Mode f=a[i], g=a[j]; if(f.mask!=g.mask)return;
 int x=(f.u+g.u)%n, y=(f.v+g.v)%n;
 if((x*x-y*y)%n)return;
 int err=0;
 for(int s=0;s<nf;++s)if(f.mask&(1<<s)){
    int p=prime[s]; if(x%p==0||y%p==0)return;
    int sign=((x-y)%p==0)?1:-1;
    if((y-sign*x)%p || (g.u-sign*f.v)%p || (g.v-sign*f.u)%p)err=1;
 }
 if((f.v*g.u)%n==0 && (f.u*g.v)%n==0)err=1;
 atomicAdd(c+__popc(f.mask),1u);
 if(err)atomicAdd(c,1u);
}
int main(){
 cudaDeviceProp prop;ok(cudaGetDeviceProperties(&prop,0));int ver;ok(cudaRuntimeGetVersion(&ver));
 printf("%s CUDA %d\n",prop.name,ver);
 printf("N modes ordered_pairs k1 k2 k3 k4 k5 errors\n");
 int ps[5]={2,3,5,7,11};
 for(int n : {30,105,210,1155,2310}){
   int pp[5]={}, nf=0;for(int p:ps)if(n%p==0)pp[nf++]=p;
   ok(cudaMemcpyToSymbol(prime,pp,sizeof(pp)));
   std::vector<Mode> a;
   for(int u=0;u<n;u++)for(int v=0;v<n;v++)if((u||v)&&(u*v)%n==0){
     int mask=0; for(int i=0;i<nf;i++)if(u%pp[i]||v%pp[i])mask|=1<<i;
     a.push_back({u,v,mask});
   }
   int m=int(a.size()); Mode *d; unsigned *c,h[6];
   ok(cudaMalloc(&d,m*sizeof(Mode)));ok(cudaMalloc(&c,sizeof(h)));ok(cudaMemset(c,0,sizeof(h)));
   ok(cudaMemcpy(d,a.data(),m*sizeof(Mode),cudaMemcpyHostToDevice));
   inspect<<<dim3(m,(m+127)/128),128>>>(d,m,n,nf,c);ok(cudaGetLastError());
   ok(cudaMemcpy(h,c,sizeof(h),cudaMemcpyDeviceToHost));ok(cudaFree(d));ok(cudaFree(c));
   printf("%d %d %lld",n,m,1LL*m*m);
   for(int i=1;i<=5;i++)printf(" %u",h[i]);
   printf(" %u\n",h[0]);if(h[0])return 1;
 }
}
