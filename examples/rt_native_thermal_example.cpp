// Python-independent Athena++-style source step (CGS; no Athena++ headers).
// Compile against libctrt.a. Real host EOS, conserved-variable and unit
// conversion hooks must be supplied by the hydro application.
#include "ct_rt_thermal.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
int main(int argc,char** argv){
    if(argc!=2){std::cerr<<"usage: "<<argv[0]<<" modern-warm-809.ctthermal\n";return 2;}
    try{
        // Once per rank, prior to starting meshblock workers.
        ct::ThermalTable table(argv[1]);
        std::array<double,10> a={1.,.1,0.,0.,0.,0.,0.,0.,0.,0.};
        std::array<double,112> f{};int j=0;
        for(int z:{1,2,6,7,8,10,12,14,16,26}){f[j+z]=1.;j+=z+1;}
        double t=1e6,nh=100.,ne,cooling;int32_t status;
        if(ct_rt_thermal_rates(table.get(),1,&t,&nh,a.data(),f.data(),&ne,&cooling,&status,1)||status)
            throw std::runtime_error("initial rate failed");
        // Ideal monatomic thermal gas, constant populations and mass density.
        const double cv=1.5*1.380649e-16*(1.1*nh+ne);
        const double old_internal=cv*t;
        const double dt=0.02*old_internal/cooling;
        ct_thermal_options options{1e4,1e-5,1e-3,.1,10000};
        ct_thermal_cell cell{t,nh,cv,0.25*cooling,dt};
        ct_thermal_result result{};
        // If already inside an Athena++ meshblock OpenMP region, use threads=1.
        if(ct_rt_thermal_step(table.get(),1,a.data(),f.data(),&cell,&options,&result,1)||result.status)
            throw std::runtime_error("thermal source step rejected");
        // Athena++ conserved total energy update: thermal delta ONLY, not
        // replacement of total energy; kinetic and magnetic parts unchanged.
        const double new_internal=old_internal+result.thermal_delta_erg_cm3;
        if(!std::isfinite(new_internal)||std::abs(new_internal-cv*result.temperature_K)>1e-12*old_internal)
            throw std::runtime_error("energy update mismatch");
        std::cout<<"PASS standalone thermal source step: T="<<t<<" -> "<<result.temperature_K
                 <<" K, delta_u="<<result.thermal_delta_erg_cm3<<" erg/cm3, substeps="
                 <<result.accepted_steps<<", owned_bytes="<<ct_rt_thermal_owned_bytes(table.get())<<"\n";
        // Table destructor after all meshblock workers join.
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
