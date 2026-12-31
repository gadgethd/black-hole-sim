#include "flyby.hpp"
#include <cassert>
using namespace umbra;
int main(){
    Flyby track;
    track.origin={59,.3,-3.1,.48,-.3,2.89,1.72};
    auto a=track.at(0);
    assert(a.r==track.origin.r&&a.theta==track.origin.theta&&a.yaw==track.origin.yaw);
    for(int frame=1;frame<=3*84*60;++frame){
        auto v=track.at(frame/60.);
        assert(v.r>=25&&v.r<=59&&v.theta>0&&v.theta<pi);
        assert(v.fov>0&&v.fov<pi&&!v.stereo&&!v.rain);
        auto x=a.axes(),y=v.axes();
        assert(std::abs(wrapped(v.phi-a.phi))<.005);
        assert(std::abs(v.r-a.r)<.25&&std::abs(v.fov-a.fov)<.02);
        assert((x.forward-y.forward).length()<.02&&(x.up-y.up).length()<.03);
        if(frame>300){
            auto next=track.at(frame/60.+Flyby::period);
            assert(std::abs(v.r-next.r)<1e-10&&std::abs(wrapped(v.phi-next.phi))<1e-10);
        }
        a=v;
    }
}
