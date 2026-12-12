#pragma once
// Level-scheduled ILU(0) of  I + dt M d1^T S2 d1  (natural edge ordering): the same preconditioner as the CPU
// ImplicitInduction on one rank.  Rows without resistivity are identity rows and carry only their diagonal.
#include "device.cuh"
#include <algorithm>
#include <cmath>
__global__ void ilu_assemble(int n,const int*rp,const int*col,const double*coef,const int*dir,double dt,double shift,double*val){
 int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;
 for(int k=rp[i];k<rp[i+1];k++){
  int c=col[k];double v=(dir[i]||dir[c])?(c==i?1.:0.):(c==i?1.:0.)+dt*coef[k];
  if(c==i&&!dir[i])v+=shift*dt*coef[k];
  val[k]=v;
 }
}
__device__ void factor_row(int i,const int*rp,const int*col,const int*diag,double*val){
 for(int kk=rp[i];kk<diag[i];kk++){
  int k=col[kk];double lik=val[kk]/val[diag[k]];val[kk]=lik;
  for(int jj=diag[k]+1;jj<rp[k+1];jj++){
   int want=col[jj],lo=rp[i],hi=rp[i+1];
   while(lo<hi){int mid=(lo+hi)/2;if(col[mid]<want)lo=mid+1;else hi=mid;}
   if(lo<rp[i+1]&&col[lo]==want)val[lo]-=lik*val[jj];
  }
 }
 if(!(fabs(val[diag[i]])>1e-12))val[diag[i]]=1.;
}
__device__ void lower_row(int i,const int*rp,const int*col,const int*diag,const double*val,const int*dir,const double*v,double*z){
 double s=dir[i]?0.:v[i];for(int k=rp[i];k<diag[i];k++)s-=val[k]*z[col[k]];z[i]=s;
}
__device__ void upper_row(int i,const int*rp,const int*col,const int*diag,const double*val,const int*dir,double*z){
 double s=z[i];for(int k=diag[i]+1;k<rp[i+1];k++)s-=val[k]*z[col[k]];z[i]=dir[i]?0.:s/val[diag[i]];
}
// A large level is one data-parallel launch; a run of small levels [first,last) shares one thread block that
// advances level by level (__syncthreads), which avoids thousands of kernel launches per preconditioner call.
#define LEVELS(ROW) \
 if(first+1==last){int t=blockIdx.x*blockDim.x+threadIdx.x;if(t<ptr[first+1]-ptr[first]){int i=rows[ptr[first]+t];ROW;}} \
 else for(int l=first;l<last;l++){for(int t=ptr[l]+threadIdx.x;t<ptr[l+1];t+=blockDim.x){int i=rows[t];ROW;}__syncthreads();}
__global__ void ilu_factor(int first,int last,const int*ptr,const int*rows,const int*rp,const int*col,const int*diag,double*val){
 LEVELS(factor_row(i,rp,col,diag,val))
}
__global__ void ilu_lower(int first,int last,const int*ptr,const int*rows,const int*rp,const int*col,const int*diag,const double*val,const int*dir,const double*v,double*z){
 LEVELS(lower_row(i,rp,col,diag,val,dir,v,z))
}
__global__ void ilu_upper(int first,int last,const int*ptr,const int*rows,const int*rp,const int*col,const int*diag,const double*val,const int*dir,double*z){
 LEVELS(upper_row(i,rp,col,diag,val,dir,z))
}
struct Ilu {
 int n=0;int*rp=nullptr,*col=nullptr,*diag=nullptr,*lrows=nullptr,*urows=nullptr;double*coef=nullptr,*val=nullptr;
 std::vector<int> lptr,uptr;const int*dir=nullptr;int*dlptr=nullptr,*duptr=nullptr;
 struct Run {int first,last,blocks,threads;};std::vector<Run> lrun,urun;
 static constexpr int MERGE=256;   // levels up to this many rows are merged into single-block launches
 static std::vector<Run> plan(const std::vector<int>&ptr){
  std::vector<Run>out;int depth=int(ptr.size())-1;
  for(int l=0;l<depth;){
   int count=ptr[l+1]-ptr[l];
   if(count>MERGE){out.push_back({l,l+1,(count+127)/128,128});++l;continue;}
   int e=l;while(e<depth&&ptr[e+1]-ptr[e]<=MERGE)++e;
   if(e==l+1)out.push_back({l,e,(count+127)/128,128});else out.push_back({l,e,1,1024});
   l=e;
  }
  return out;
 }
 // host connectivity: e2f (ep,ef,es), f2e (qp,qe,qs); m = eta/star1 per edge
 void build(Arena&a,int ne,const std::vector<int>&ep,const std::vector<int>&ef,const std::vector<int>&es,const std::vector<int>&qp,
            const std::vector<int>&qe,const std::vector<int>&qs,const std::vector<double>&m,const std::vector<double>&star2,const int*device_dir){
  n=ne;dir=device_dir;std::vector<int>hrp(1,0),hcol,hdiag(ne);std::vector<double>hcoef;std::vector<std::pair<int,double>>row;
  for(int e=0;e<ne;e++){
   row.clear();row.emplace_back(e,0.);
   if(m[e]!=0)for(int k=ep[e];k<ep[e+1];k++){int f=ef[k];for(int q=qp[f];q<qp[f+1];q++)row.emplace_back(qe[q],m[e]*es[k]*qs[q]*star2[f]);}
   std::stable_sort(row.begin(),row.end(),[](const auto&x,const auto&y){return x.first<y.first;});
   for(size_t i=0;i<row.size();){
    size_t j=i;double sum=0;for(;j<row.size()&&row[j].first==row[i].first;++j)sum+=row[j].second;
    if(row[i].first==e)hdiag[e]=int(hcol.size());
    hcol.push_back(row[i].first);hcoef.push_back(sum);i=j;
   }
   if(hcol.size()>2000000000u)throw std::runtime_error("ILU pattern exceeds 32-bit indexing");
   hrp.push_back(int(hcol.size()));
  }
  auto schedule=[&](bool lower,std::vector<int>&ptr){
   std::vector<int>level(ne,0);int depth=0;
   for(int s=0;s<ne;s++){
    int i=lower?s:ne-1-s,l=0;
    int b=lower?hrp[i]:hdiag[i]+1,z=lower?hdiag[i]:hrp[i+1];
    for(int k=b;k<z;k++)l=std::max(l,level[hcol[k]]+1);
    level[i]=l;depth=std::max(depth,l+1);
   }
   ptr.assign(depth+1,0);for(int i=0;i<ne;i++)ptr[level[i]+1]++;for(int l=0;l<depth;l++)ptr[l+1]+=ptr[l];
   std::vector<int>rows(ne),fill(ptr.begin(),ptr.end()-1);for(int i=0;i<ne;i++)rows[fill[level[i]]++]=i;return rows;
  };
  lrows=a.upload(schedule(true,lptr));urows=a.upload(schedule(false,uptr));
  dlptr=a.upload(lptr);duptr=a.upload(uptr);lrun=plan(lptr);urun=plan(uptr);
  rp=a.upload(hrp);col=a.upload(hcol);diag=a.upload(hdiag);coef=a.upload(hcoef);val=a.alloc<double>(hcol.size());
 }
 void factor(double dt,double shift){
  ilu_assemble<<<blocks(n),128>>>(n,rp,col,coef,dir,dt,shift,val);
  for(auto r:lrun)ilu_factor<<<r.blocks,r.threads>>>(r.first,r.last,dlptr,lrows,rp,col,diag,val);
 }
 void apply(const double*v,double*z){
  for(auto r:lrun)ilu_lower<<<r.blocks,r.threads>>>(r.first,r.last,dlptr,lrows,rp,col,diag,val,dir,v,z);
  for(auto r:urun)ilu_upper<<<r.blocks,r.threads>>>(r.first,r.last,duptr,urows,rp,col,diag,val,dir,z);
 }
};
