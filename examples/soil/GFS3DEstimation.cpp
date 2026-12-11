#include <kernels/Kernel.hpp>
#include <api/ExaGeoStat.hpp>
#include <runtime/parsec/ParsecHeader.h>
extern "C" {
#include <runtime/parsec/jdf/JobDescriptionFormat.h>
}
#include <mpi.h>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <iostream>
#include <dlfcn.h>
using namespace exageostat;
struct Rows {std::vector<double> x,y,h,z;};
Rows read(const char* path){if(!path)throw std::runtime_error("Missing input path");std::ifstream in(path);if(!in)throw std::runtime_error("Cannot open input");Rows a;std::string s;while(std::getline(in,s)){std::istringstream ss(s);double x,y,h,z;char c,d,e;if(!(ss>>x>>c>>y>>d>>h>>e>>z)||c!=','||d!=','||e!=','||!std::isfinite(h)||!std::isfinite(x)||!std::isfinite(y)||!std::isfinite(z))throw std::runtime_error("Invalid CSV");a.h.push_back(h);a.x.push_back(x);a.y.push_back(y);a.z.push_back(z);}return a;}
int main(int argc,char**argv){
 configurations::Configurations cfg;cfg.InitializeArguments(argc,argv);
 if(cfg.GetDimension()!=common::Dimension3D || cfg.GetDistanceMetric()!=common::DistanceMetric(0) || !std::getenv("GFS_XYZ_BIN"))throw std::invalid_argument("GFS3D_MP requires XYZ paired inputs, 3D dimension and Euclidean distance");
 auto train=read(std::getenv("SOIL_TRAIN_CSV"));int real_n=train.z.size(),nb=cfg.GetDenseTileSize();cfg.SetProblemSize(((real_n+nb-1)/nb)*nb);
 std::string real_text=std::to_string(real_n);setenv("SOIL_REAL_N",real_text.c_str(),1);
 auto start=cfg.GetStartingTheta();auto *kernel=plugins::PluginRegistry<kernels::Kernel<double>>::Create(cfg.GetKernelName(),cfg.GetTimeSlot());cfg.InitializeAllTheta();cfg.SetStartingTheta(start);delete kernel;
 auto hardware=ExaGeoStatHardware(cfg);int rank=0;MPI_Comm_rank(MPI_COMM_WORLD,&rank);
 Dl_info blas_info{};if(!dladdr(dlsym(RTLD_DEFAULT,"cblas_dgemm"),&blas_info)||!blas_info.dli_fname||std::string(blas_info.dli_fname).find("openblas")==std::string::npos)throw std::runtime_error("OpenBLAS binding required");
 if(rank==0)std::cout<<"SOIL_BLAS "<<blas_info.dli_fname<<"\nSOIL_REAL_INPUT train="<<train.z.size()<<" physical="<<cfg.GetProblemSize()<<" tile="<<nb<<"\n";
 if(rank==0)std::cout<<"GFS_DISTANCE euclidean_xyz_km dimension=3 nugget=1e-6\n";
 double model_started=MPI_Wtime();
 std::unique_ptr<ExaGeoStatData<double>> data;
 api::ExaGeoStat<double>::ExaGeoStatLoadData(cfg,data);
 double llh=0;
 llh=api::ExaGeoStat<double>::ExaGeoStatDataModeling(cfg,data);
 if(rank==0)std::cout<<"SOIL_MODEL_WALL_SECONDS "<<std::setprecision(17)<<MPI_Wtime()-model_started<<std::endl;
 if(!std::isfinite(llh))MPI_Abort(MPI_COMM_WORLD,3);
 if(rank==0){std::ofstream f("fitted-theta.txt");f<<std::setprecision(17);for(auto t:cfg.GetEstimatedTheta())f<<t<<'\n';f<<"LLH "<<llh<<'\n';}

}
