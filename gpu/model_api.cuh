#pragma once
// C ABI of the Lunar and Mars libraries.  State layout: U[species][cell][5], face flux, warm-start correction.
extern "C" {
const char* mg_error(){return error_message.c_str();}
size_t mg_config_size(){return sizeof(Cfg);}
void* mg_create(const char*file,int device){
 try{auto h=load_bundle(file);auto s=std::make_unique<Solver>();s->init(h,device);return s.release();}
 catch(const std::exception&e){error_message=e.what();return nullptr;}
}
void mg_destroy(void*p){delete static_cast<Solver*>(p);}
const char* mg_device(void*p){return static_cast<Solver*>(p)->name.c_str();}
double mg_step(void*p,double cap){
 auto*s=static_cast<Solver*>(p);try{return s->step(cap);}catch(const std::exception&e){error_message=e.what();s->failed=true;return -1.;}
}
int mg_info(void*p,double*out,int64_t*ints){
 auto*s=static_cast<Solver*>(p);out[0]=s->time;out[1]=s->last_dt;out[2]=s->last_res;out[3]=s->d.c.gamma;
 ints[0]=s->d.c.nc;ints[1]=s->d.c.nf;ints[2]=s->d.c.ne;ints[3]=s->steps;ints[4]=s->iterations;ints[5]=s->floored;return 0;
}
int mg_state(void*p,double*u,double*phi,double*corr,int restore,double time,int64_t steps){
 try{auto*s=static_cast<Solver*>(p);ck(cudaSetDevice(s->device));
 auto transfer=[&](double*host,double*dev,size_t n){ck(cudaMemcpy(restore?dev:host,restore?host:dev,n*8,restore?cudaMemcpyHostToDevice:cudaMemcpyDeviceToHost));};
 transfer(u,s->u,size_t(5*NSPECIES)*s->d.c.nc);transfer(phi,s->d.phi,s->d.c.nf);transfer(corr,s->corr,s->d.c.ne);
 if(restore){s->time=time;s->steps=steps;s->failed=false;}return 0;
 }catch(const std::exception&e){error_message=e.what();return -1;}
}
}
