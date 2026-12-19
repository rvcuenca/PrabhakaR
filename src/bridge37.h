// Scalar probes in mean-one precision. Loss, not a stationary assumption.
extern "C" int pn_probes37(int d,int bits,arb_srcptr a,arb_srcptr de,
                         arb_srcptr al,int count,const double* u,double* out) noexcept{
    try{
        using namespace pnfix;
        vx::Solver::platform();cell::pr=bits;
        Ball t[3];
        arb_set(t[0],a);arb_set(t[1],de);arb_set(t[2],al);
        vx::Radial radial(t[0],t[1],t[2],d);
        for(int i=0;i<count;i++)out[i]=cell::down(radial.price(cell::real(u[i])));
        return 0;
    }catch(...){return 1;}
}
