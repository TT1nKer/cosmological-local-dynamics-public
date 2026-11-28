// Minimal caller of the unmodified upstream Fields::compmass() routine.
#include <cmath>
#include <iomanip>
#include <iostream>
#include "PIC_general.h"
int main(){
    std::cout<<"dr,rho,computed_inner_mass,exact_inner_mass,computed_first_accel,exact_first_accel,total_mass,expected_grid_sum\n";
    for(double h:{.04,.02,.01,.005})for(double density:{1.,3.}){
        Fields fields(h,101,0.);
        fields.rho.setallzero();
        // Constant density around the origin; zero well before the outer edge.
        double expected=0;
        for(int k=0;k<50;k++){
            fields.rho.setind(k,density);
            expected+=4*M_PI*h*std::pow(k*h,2)*density;
        }
        fields.compmass();
        std::cout<<std::setprecision(17)<<h<<","<<density<<","<<fields.mass.atind(1)<<","<<4*M_PI*density*h*h*h/3<<","<<fields.potprime.atind(1)<<","<<4*M_PI*density*h/3<<","<<fields.getmtot()<<","<<expected<<"\n";
    }
}
