/* Clone short trajectories in one process. Parent is never advanced in place. */
int main(int argc,char **argv) {
    if(argc!=7) { fprintf(stderr,"micro IN OUT Q R CLONES SEED\n"); return 2; }
    FILE *f=fopen(argv[1],"rb"); if(!f) {perror(argv[1]);return 2;}
    u64 h[4]; if(fread(h,8,4,f)!=4) return 2; fclose(f);
    Grid g=grid_new(h[1],h[2]); load_grid(&g,argv[1]);
    size_t bytes=(size_t)g.Lx*g.Ly/8;
    u64 *initial=malloc(bytes); memcpy(initial,g.a,bytes);
    double q=atof(argv[3]),r=atof(argv[4]);
    int clones=atoi(argv[5]); u64 seed=strtoull(argv[6],NULL,10);
    if(r<=0||r>1||clones<2||q<0||q>.5||g.Lx!=g.Ly) return 2;
    Model M={0};
    for(int s=0;s<2;s++) for(int k=0;k<9;k++) {
        int j=s?8-k:k;
        M.f[s][k]=r*(.25*(j==3||j>=6)+.5*j/8+(j==2?q:0));
    }
    model_quantise(&M);
    DnsimGpu *gpu=dnsim_gpu_init(&M,sizeof(M),g.W,g.Ly,initial,0);
    u64 times[10]={1};int nt=1;
    for(int tau=1;tau<=128;tau*=2) {
        u64 t=llround(tau/r); if(t>times[nt-1]) times[nt++]=t;
    }
    f=fopen(argv[2],"wb");if(!f) {perror(argv[2]);return 2;}
    u64 header[4]={0x314F5243494D4E44ULL,(u64)g.Lx,(u64)clones,(u64)nt};
    fwrite(header,8,4,f); fwrite(times,8,nt,f); fwrite(initial,1,bytes,f);
    for(int c=0;c<clones;c++) {
        u64 k=seed+(u64)c*0x9E3779B97F4A7C15ULL;
        M.key[0]=(u32)k; M.key[1]=(u32)(k>>32);
        dnsim_gpu_reset(gpu,&M,initial,0);
        for(int j=0;j<nt;j++) {
            dnsim_gpu_advance(gpu,times[j]); dnsim_gpu_download(gpu,g.a,NULL);
            if(fwrite(g.a,1,bytes,f)!=bytes) {perror("micro write");return 1;}
        }
    }
    if(fclose(f)) return 1;
    dnsim_gpu_finish(gpu);free(g.a);free(initial);
    return 0;
}
