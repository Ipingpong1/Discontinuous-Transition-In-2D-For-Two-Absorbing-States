#include "schedule.cuh"
/* Independent scalar neighbour counting and scalar U<p decisions. */
int main(int argc,char **argv) {
    if(argc!=9) { fprintf(stderr,"reference IN OUT STEPS Q R LAMBDA SEED MODE(colored|random)\n"); return 2; }
    FILE *f=fopen(argv[1],"rb"); if(!f) return 2;
    u64 h[4]; if(fread(h,8,4,f)!=4) return 2; fclose(f);
    Grid g=grid_new(h[1],h[2]); u64 t0=load_grid(&g,argv[1]);
    int L=g.Lx,H=g.Ly; size_t N=(size_t)L*H;
    unsigned char *cur=malloc(N),*old=malloc(N),*next=malloc(N);
    for(size_t i=0;i<N;i++) cur[i]=(g.a[i/64]>>(i%64))&1;
    double q=atof(argv[4]),r=atof(argv[5]),lambda=atof(argv[6]);
    u64 seed=strtoull(argv[7],NULL,10); u32 key[2]={(u32)seed,(u32)(seed>>32)};
    u32 p=lambda==1?0:(u32)llround(lambda*4294967296.0);
    u64 threshold[9];
    for(int j=0;j<9;j++) threshold[j]=llround(r*(.25*(j==3||j>=6)+.5*j/8+(j==2?q:0))*4294967296.0);
    int random_order=!strcmp(argv[8],"random");
    for(u32 t=t0+1;t<=t0+strtoul(argv[3],NULL,10);t++) {
        memcpy(old,cur,N);
        if(random_order) {
            // Random sequential with replacement: N independent attempted sites.
            // This is a small-lattice reference, not exact continuous time.
            for(size_t a=0;a<N;a++) {
                u32 ctr[4]={t,(u32)a,(u32)(a>>32),0x52534551},out[4];
                philox4x32_10(ctr,key,out);
                size_t i=((u64)out[0]*N)>>32; int y=i/L,x=i%L,k=0;
                for(int dy=-1;dy<=1;dy++) for(int dx=-1;dx<=1;dx++) if(dx||dy)
                    k+=cur[((y+dy+H)%H)*L+(x+dx+L)%L]!=cur[i];
                if((u64)out[1]<threshold[k]) cur[i]^=1;
            }
            continue;
        }
        for(int stage=0;stage<4;stage++) {
            int color=schedule_color(t,key,stage);
            memcpy(next,cur,N);
            for(int y=color/2;y<H;y+=2) for(int wx=0;wx<g.W;wx++) {
                rstream st; rs_init(&st,key,t,y,wx);
                u64 planes[32]; for(int b=31;b>=0;b--) planes[b]=rs_next(&st);
                u64 choice=lambda==1?~(u64)0:schedule_select(t,y,wx,key,p);
                for(int lane=color%2;lane<64;lane+=2) {
                    int x=64*wx+lane; size_t i=(size_t)y*L+x;
                    unsigned char *read=((choice>>lane)&1)?cur:old;
                    int k=0;
                    for(int dy=-1;dy<=1;dy++) for(int dx=-1;dx<=1;dx++) if(dx||dy)
                        k+=read[((y+dy+H)%H)*L+(x+dx+L)%L]!=read[i];
                    u32 u=0; for(int b=0;b<32;b++) u|=(u32)((planes[b]>>lane)&1)<<b;
                    if((u64)u<threshold[k]) next[i]^=1;
                }
            }
            unsigned char *swap=cur;cur=next;next=swap;
        }
    }
    memset(g.a,0,N/8);
    for(size_t i=0;i<N;i++) g.a[i/64]|=(u64)cur[i]<<(i%64);
    save_atomic(&g,t0+strtoul(argv[3],NULL,10),argv[2]);
    free(g.a); free(cur); free(old); free(next);
    return 0;
}
