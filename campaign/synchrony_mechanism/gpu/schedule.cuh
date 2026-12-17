/* Depends only on Philox and bern, usable in CPU references and CUDA. */
#ifndef __CUDACC__
#define __device__
#define __forceinline__ inline
#endif
static __device__ __forceinline__ int schedule_color(u32 t,const u32 key[2],int stage)
{
    u32 ctr[4]={t,0,0,0x434F4C52u}, out[4];
    do { philox4x32_10(ctr,key,out); ctr[2]++; } while (out[0]>=4294967280u);
    int p=out[0]%24, a[4]={0,1,2,3}, factorial[4]={6,2,1,1};
    for(int k=0;k<=stage;k++) {
        int j=p/factorial[k]; p%=factorial[k];
        int color=a[j];
        if(k==stage) return color;
        for(int z=j;z<3-k;z++) a[z]=a[z+1];
    }
    return 0;
}
static __device__ __forceinline__ u64 schedule_select(u32 t,int y,int x,const u32 key[2],u32 p)
{
    if(!p) return 0;
    rstream stream;
    rs_init(&stream,key,t,(u32)y,(u32)x);
    stream.ctr[3]=0x52454652u;
#ifdef __CUDACC__
    return bern(p,__ffs((int)p)-1,~(u64)0,&stream);
#else
    return bern(p,__builtin_ctz(p),~(u64)0,&stream);
#endif
}
