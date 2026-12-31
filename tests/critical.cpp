#include "../src/critical.hpp"
#include "../src/geodesic.cuh"
#include <iostream>
#include <stdexcept>

using namespace umbra;
static void require(bool ok,const char* why){
    if(!ok)throw std::runtime_error(why);
}

int main(){
    unsigned pairs=0;
    double worstNorm=0,worstPotential=0;
    for(double a:{-.998,-.8,-.01,0.,1.e-12,.57,.998}){
        for(double th:{.002,.5,pi/2,2.5,pi-.002}){
            for(double r:{orbit::horizon(a)+.035,2.7,3.,7.,40.,250.}){
                CriticalCurve curve(r,a,th);
                auto camera=gr::camera(r,a,th,0.,false);
                for(int i=0;i<24;i++){
                    const double angle=i*pi/12.;
                    auto hit=curve.at(angle);
                    const auto d=hit.direction;
                    const double p=hit.photonRadius;
                    const double P=p*p+a*a-a*hit.xi;
                    const double R=P*P-(p*p+a*a-2*p)*hit.K;
                    double error=std::max(std::abs(R),std::abs(4*p*P-2*(p-1)*hit.K));
                    worstPotential=std::max(worstPotential,error);
                    worstNorm=std::max(worstNorm,std::abs(d.length()-1));
                    require(error<2.e-10,"Kerr double root");
                    require(std::abs(d.length()-1)<2.e-11,"unit observer direction");
                    if(a==0){
                        double sine=std::sqrt(27.*(1.-2./r))/r;
                        require(std::abs(std::hypot(d.y,d.z)-sine)<1e-13,"Schwarzschild critical angle");
                    }
                    // Test both sides of the predicted boundary. A radial
                    // perturbation alone fails at a tangential sight line.
                    auto tangent=curve.at(angle+.0001).direction-curve.at(angle-.0001).direction;
                    auto normal=cross(d,tangent).unit();
                    auto classify=[&](V v){
                        v=v.unit();
                        return gr::trace(camera,{v.x,v.y,v.z},0.,0.,.019,4200).kind;
                    };
                    int inside=classify(d-normal*1.e-5),outside=classify(d+normal*1.e-5);
                    if(!((inside==0&&outside==2)||(inside==2&&outside==0))){
                        std::cerr<<"a="<<a<<" theta="<<th<<" r="<<r<<" chi="<<angle
                                 <<" got "<<inside<<" / "<<outside<<"\n";
                        return 1;
                    }
                    ++pairs;
                }
            }
        }
    }
    std::cout<<"Critical curve bracketed by "<<pairs<<" capture/escape pairs, max norm error "
             <<worstNorm<<", potential residual "<<worstPotential<<"\n";
}
