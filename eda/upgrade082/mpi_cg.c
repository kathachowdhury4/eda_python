/* Distributed CSR Jacobi-preconditioned conjugate gradient.
   MPI ranks each store their own matrix rows; vectors are gathered per
   matvec. Binary little-endian int64/double input, homogeneous machines. */
#if __has_include(<mpi.h>)
#include <mpi.h>
#else
/* Explicit Open MPI libmpi.so.40 ABI fallback, only used by the launcher
   after confirming Open MPI 5 and presence of exported handles. */
typedef void *MPI_Comm;typedef void *MPI_Datatype;typedef void *MPI_Op;
extern char ompi_mpi_comm_world,ompi_mpi_double,ompi_mpi_op_sum;
#define MPI_COMM_WORLD ((MPI_Comm)&ompi_mpi_comm_world)
#define MPI_DOUBLE ((MPI_Datatype)&ompi_mpi_double)
#define MPI_SUM ((MPI_Op)&ompi_mpi_op_sum)
extern int MPI_Init(int*,char***),MPI_Finalize(void),MPI_Comm_rank(MPI_Comm,int*),MPI_Comm_size(MPI_Comm,int*),MPI_Abort(MPI_Comm,int);
extern int MPI_Allreduce(const void*,void*,int,MPI_Datatype,MPI_Op,MPI_Comm);
extern int MPI_Allgatherv(const void*,int,MPI_Datatype,void*,const int*,const int*,MPI_Datatype,MPI_Comm);
extern int MPI_Gatherv(const void*,int,MPI_Datatype,void*,const int*,const int*,MPI_Datatype,int,MPI_Comm);
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <limits.h>
#define DIE(cond) if(cond){fprintf(stderr,"MPI-CG failure line %d\n",__LINE__);MPI_Abort(MPI_COMM_WORLD,2);}
#define ALLOC(p,n) p=calloc((size_t)(n),sizeof(*p));DIE(!(p))
#define READ(p,n) DIE(fread(p,sizeof(*p),(size_t)(n),f)!=(size_t)(n))
static double dot(double*a,double*b,int n){double d=0,g=0;for(int i=0;i<n;i++)d+=a[i]*b[i];MPI_Allreduce(&d,&g,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);return g;}
int main(int argc,char**argv){
 MPI_Init(&argc,&argv);int rank,size;MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&size);DIE(argc!=5);
 double tol=strtod(argv[3],0);int maxit=atoi(argv[4]);DIE(tol<=0||maxit<=0);
 FILE*f=fopen(argv[1],"rb");DIE(!f);int64_t head[2];READ(head,2);int64_t nn=head[0],nz=head[1];DIE(nn<1||nn>INT_MAX||nz<nn||size>nn);
 int n=(int)nn,*counts,*disp;ALLOC(counts,size);ALLOC(disp,size);
 for(int i=0;i<size;i++){disp[i]=(int)(nn*i/size);counts[i]=(int)(nn*(i+1)/size)-disp[i];}
 int start=disp[rank],m=counts[rank];int64_t *rp,*col;ALLOC(rp,m+1);DIE(fseek(f,(long)(16+8LL*start),SEEK_SET));READ(rp,m+1);
 int64_t begin=rp[0],localnz=rp[m]-begin;DIE(begin<0||localnz<=0||rp[m]>nz);
 ALLOC(col,localnz);DIE(fseek(f,(long)(16+8*(nn+1+begin)),SEEK_SET));READ(col,localnz);
 double *val,*x,*r,*p,*z,*ap,*diag,*global;ALLOC(val,localnz);DIE(fseek(f,(long)(16+8*(nn+1+nz+begin)),SEEK_SET));READ(val,localnz);
 ALLOC(x,m);ALLOC(r,m);ALLOC(p,m);ALLOC(z,m);ALLOC(ap,m);ALLOC(diag,m);ALLOC(global,n);
 DIE(fseek(f,(long)(16+8*(nn+1+2*nz+start)),SEEK_SET));READ(r,m);fclose(f);
 for(int i=0;i<=m;i++)rp[i]-=begin;
 for(int i=0;i<m;i++){for(int64_t j=rp[i];j<rp[i+1];j++){DIE(col[j]<0||col[j]>=nn);if(col[j]==start+i)diag[i]+=val[j];}DIE(diag[i]<=0);z[i]=r[i]/diag[i];p[i]=z[i];}
 double bnorm=sqrt(dot(r,r,m)),rho=dot(r,z,m),res=bnorm;int it=0;
 while(res>tol*fmax(bnorm,1e-30)&&it<maxit){it++;MPI_Allgatherv(p,m,MPI_DOUBLE,global,counts,disp,MPI_DOUBLE,MPI_COMM_WORLD);
 for(int i=0;i<m;i++){ap[i]=0;for(int64_t j=rp[i];j<rp[i+1];j++)ap[i]+=val[j]*global[col[j]];}
 double denom=dot(p,ap,m);DIE(!(denom>0));double alpha=rho/denom;
 for(int i=0;i<m;i++){x[i]+=alpha*p[i];r[i]-=alpha*ap[i];z[i]=r[i]/diag[i];}
 res=sqrt(dot(r,r,m));double next=dot(r,z,m),beta=next/rho;rho=next;
 for(int i=0;i<m;i++)p[i]=z[i]+beta*p[i];}
 MPI_Gatherv(x,m,MPI_DOUBLE,global,counts,disp,MPI_DOUBLE,0,MPI_COMM_WORLD);
 if(rank==0){FILE*out=fopen(argv[2],"wb");DIE(!out);DIE(fwrite(global,sizeof(double),n,out)!=(size_t)n);fclose(out);printf("{\"iterations\":%d,\"relative_residual\":%.17g,\"ranks\":%d}\n",it,res/fmax(bnorm,1e-30),size);}
 MPI_Finalize();return res<=tol*fmax(bnorm,1e-30)?0:3;
}
