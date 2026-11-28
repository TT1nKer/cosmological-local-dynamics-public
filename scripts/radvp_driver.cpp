// Adapter for Christopher Straub's radVP, pinned by prepare_radvp.py.
// Original force deposition and Runge-Kutta scheme remain in the author code.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
#include "PIC_VP.h"

double cosmolocal_alpha=0.;

void cosmolocal_observe(double t, const std::vector<ParPos>* particles) {
    static std::ofstream out("moments.csv");
    static bool first=true;
    if(first){out<<"time,mass,inertia,moment_scale,kinetic,rank_gravity,total_rank_energy,max_radius\n";first=false;}
    std::vector<const ParPos*> ordered;ordered.reserve(particles->size());
    double M=0,I=0,K=0,maxr=0;
    for(const auto& p:*particles){
        const double m=p.f*p.vol;M+=m;I+=m*p.r*p.r;
        K+=.5*m*(p.w*p.w+p.L/(p.r*p.r));maxr=std::max(maxr,p.r);ordered.push_back(&p);
    }
    std::sort(ordered.begin(),ordered.end(),[](auto a,auto b){return a->r<b->r;});
    double enclosed=0,W=0;
    for(auto p:ordered){const double m=p->f*p->vol;W-=m*(enclosed+.5*m)/p->r;enclosed+=m;}
    out<<std::setprecision(17)<<t<<","<<M<<","<<I<<","<<std::sqrt(5*I/(3*M))<<","<<K<<","<<W<<","<<K+W-.5*cosmolocal_alpha*I<<","<<maxr<<"\n";
    out.flush();
}

int main(int argc,char** argv){
    if(argc!=7){std::cerr<<"usage: driver initial.txt T dr dt alpha buffer\n";return 2;}
    std::ifstream input(argv[1]);std::vector<ParPos> particles;
    double r,w,L,m;
    while(input>>r>>w>>L>>m){ParPos p;p.r=r;p.w=w;p.L=L;p.E=0;p.f=m;p.vol=1;p.deletepart=false;particles.push_back(p);}
    if(particles.empty())return 3;
    cosmolocal_alpha=std::stod(argv[5]);
    PICParams pp;pp.T=std::stod(argv[2]);pp.dr=std::stod(argv[3]);pp.dtoverdr=std::stod(argv[4])/pp.dr;
    pp.buffer=std::stoi(argv[6]);pp.am_tplots=100;pp.Nrplot=100;pp.am_trajparts=4;
    pp.with_chess=false;pp.partsout=false;pp.fname="cosmolocal";
    OutersVP outs(pp.fname);PIC_VP(&particles,pp,&outs);
    std::ofstream final("final_particles.txt");final<<std::setprecision(17);
    for(const auto& p:particles)final<<p.r<<" "<<p.w<<" "<<p.L<<" "<<p.f*p.vol<<"\n";
    return 0;
}
