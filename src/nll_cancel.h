// Included within nj after the definition of Rationals.
// Validate the exact declared source -> canonical tuple, independently of R.
inline int cancellation_dimension(const Rationals& source,
                                  const Rationals& canonical, int stratum) {
    const Q& rho=source[0];
    const Q& u=source[1];
    const Q& v=source[2];
    Q sum,den;
    fmpq_add(sum,u,v);
    if(fmpq_sgn(rho)<=0 || fmpq_sgn(u)<0 || fmpq_sgn(v)<0 ||
       !fmpq_equal(rho,sum))
        throw InvalidPN("the cancellation chart requires positive rho=u+v");
    const int expected=fmpq_is_zero(v) ? 0 : fmpq_is_zero(u) ? 1 : 4;
    if(stratum!=expected) throw InvalidPN("incorrect reduced cancellation stratum");
    Rationals target(3);
    if(expected>0) {
        fmpq_one(den);
        fmpq_add(den,den,rho);
        fmpq_div(target[0],rho,den);
    }
    if(expected==4) {
        fmpq_mul(den,rho,rho);
        fmpq_add(den,den,u);
        fmpq_mul(target[1],u,u);
        fmpq_div(target[1],target[1],den);
        fmpq_mul(target[2],u,v);
        fmpq_div(target[2],target[2],den);
    }
    for(int i=0;i<3;++i)
        if(!fmpq_equal(canonical[i],target[i]))
            throw InvalidPN("source cancellation shape disagrees with the canonical tuple");
    return expected==4 ? 2 : 1;
}

inline void cancellation_derivatives(Vec& J, Vec& K, const Rationals& source,
                                     int stratum, int nvar, slong p) {
    if(stratum==0) return; // every source point on this edge gives the same law
    const sj::Jet rho(Real(p,source[0]),0);
    const sj::Jet one(Real(p,1));
    std::array<sj::Jet,3> g;
    g[0]=rho*sj::inverse(one+rho);
    if(stratum==4) {
        const sj::Jet u(Real(p,source[1]),1);
        const sj::Jet inverse_den=sj::inverse(u+rho*rho);
        g[1]=u*u*inverse_den;
        g[2]=u*(rho-u)*inverse_den;
    }
    // The first two coordinate slots in the 3-variable AD engine correspond
    // to the independent source coordinates rho,u. On each edge only rho varies.
    static constexpr int packed[2][2]={{0,1},{1,3}};
    for(int i=0;i<3;++i) for(int j=0;j<nvar;++j) {
        J[i*nvar+j]=g[i].g[j];
        for(int l=0;l<nvar;++l)
            K[(i*nvar+j)*nvar+l]=g[i].h[packed[j][l]];
    }
}
