// Gaussian precision is exactly one. For y=L^{-1}(x-mu), all row
// derivatives depend only on u=sum y and S=sum y y'. Precompute them once.
struct GaussianMoments {
    const Inputs& s;
    const Vec& L;
    int d;
    slong p;
    Vec u,S,A,P,C,z;
    std::vector<int> row_index,col_index;
    GaussianMoments(const Inputs& spec,const Vec& factor,const Vec& location,slong bits,
                    Real& nll,Vec& gradient)
        : s(spec),L(factor),d(s.d),p(bits) {
        Vec y=zero(d,p);
        Real sum_squares(p);
        const bool gradient_needed=s.order>0;
        if(gradient_needed) {
            u=zero(d,p);
            S=zero(d*d,p);
        }
        for(int i=0;i<s.n;++i) {
            if((i&255)==0) { Rcpp::checkUserInterrupt(); s.check_budget(); }
            for(int j=0;j<d;++j) {
                s.data.set(y[j],i+j*s.n);
                arb_sub(y[j],y[j],location[j],p);
            }
            solve(L,y,d,p,false);
            for(int j=0;j<d;++j) {
                if(gradient_needed) {
                    arb_add(u[j],u[j],y[j],p);
                    for(int h=0;h<=j;++h) arb_addmul(S[j*d+h],y[j],y[h],p);
                } else arb_addmul(sum_squares,y[j],y[j],p);
            }
        }
        if(gradient_needed) for(int j=0;j<d;++j) arb_add(sum_squares,sum_squares,S[j*d+j],p);
        arb_mul_2exp_si(sum_squares,sum_squares,-1);
        arb_add(nll,nll,sum_squares,p);
        if(!gradient_needed) return;
        for(int j=0;j<d;++j) for(int h=0;h<j;++h) S[h*d+j]=S[j*d+h];
        z=u; solve(L,z,d,p,true);            // z=A u; A=L^{-T}, P=A A'.
        for(int j=0;j<d;++j) arb_neg(gradient[j],z[j]);
        Vec col=zero(d,p);
        C=zero(d*d,p);
        for(int h=0;h<d;++h) {
            for(int j=0;j<d;++j) col[j]=S[j*d+h];
            solve(L,col,d,p,true);
            for(int j=0;j<d;++j) C[j*d+h]=col[j]; // C=A S.
        }
        for(int i=0,off=d;i<d;++i) for(int j=0;j<=i;++j,++off) {
            if(i==j) arb_submul(gradient[off],C[i*d+j],L[i*d+i],p);
            else arb_neg(gradient[off],C[i*d+j]);
            row_index.push_back(i); col_index.push_back(j);
        }
        // Only the individual dense-Hessian columns use A and P. The
        // directional product below obtains its actions by triangular solves.
        if(!s.dense) return;
        A=zero(d*d,p);
        P=zero(d*d,p);
        for(int h=0;h<d;++h) {
            for(int j=0;j<d;++j) arb_zero(col[j]);
            arb_one(col[h]); solve(L,col,d,p,true);
            for(int j=0;j<d;++j) A[j*d+h]=col[j];
        }
        for(int i=0;i<d;++i) for(int j=0;j<=i;++j) {
            for(int l=i;l<d;++l) arb_addmul(P[i*d+j],A[i*d+l],A[j*d+l],p);
            P[j*d+i]=P[i*d+j];
        }
    }

    Real mixed(int i,int h,int l) const {
        Real value=A[i*d+l]*z[h];
        arb_addmul(value,P[i*d+h],u[l],p);
        if(h==l) arb_mul(value,value,L[h*d+h],p);
        return value;
    }

    void column(Real* result,int axis) const {
        if(axis<d) {
            for(int i=0;i<d;++i) arb_mul_si(result[i],P[i*d+axis],s.n,p);
            for(size_t t=0;t<row_index.size();++t)
                result[d+t]=mixed(axis,row_index[t],col_index[t]);
            return;
        }
        const int h=row_index[axis-d],l=col_index[axis-d];
        for(int i=0;i<d;++i) result[i]=mixed(i,h,l);
        for(size_t t=0;t<row_index.size();++t) {
            int i=row_index[t],j=col_index[t];
            Real value=P[i*d+h]*S[j*d+l];
            arb_addmul(value,A[i*d+l],C[h*d+j],p);
            arb_addmul(value,C[i*d+l],A[h*d+j],p);
            if(h==l) arb_mul(value,value,L[h*d+h],p);
            if(i==j) {
                // Extra second derivative of L_ii = exp(eta_i).
                if(i==h && j==l) arb_sub(value,value,C[i*d+i],p);
                arb_mul(value,value,L[i*d+i],p);
            }
            result[d+t]=std::move(value);
        }
    }

    // E is the triangular factor direction, B=L^{-1}E and v=L^{-1}m.
    // du=-nv-Bu; dS=-vu'-uv'-BS-SB'; dC=A(dS-E'C).
    // Direct directional assembly avoids all k-by-k Hessian storage and work.
    Vec apply(const Vec& dir) const {
        Vec result=zero(s.k,p), E=zero(d*d,p), B=zero(d*d,p),BS=zero(d*d,p);
        Vec v(dir.begin(),dir.begin()+d),col=zero(d,p);
        solve(L,v,d,p,false);
        for(size_t t=0;t<row_index.size();++t) {
            const int i=row_index[t],j=col_index[t];
            E[i*d+j]=dir[d+t];
            if(i==j) arb_mul(E[i*d+j],E[i*d+j],L[i*d+i],p);
        }
        // Both L and E are lower triangular. Solve LB=E on that triangle
        // and leave the known zeros above it exact.
        for(int i=0;i<d;++i) for(int h=0;h<=i;++h) {
            Real& b=B[i*d+h];
            arb_set(b,E[i*d+h]);
            for(int m=h;m<i;++m) arb_submul(b,L[i*d+m],B[m*d+h],p);
            arb_div(b,b,L[i*d+i],p);
        }
        for(int j=0;j<d;++j) {
            arb_mul_si(col[j],v[j],s.n,p);
            for(int h=0;h<=j;++h) arb_addmul(col[j],B[j*d+h],u[h],p);
            for(int h=j;h<d;++h) arb_addmul(col[j],E[h*d+j],z[h],p);
            for(int h=0;h<d;++h) for(int m=0;m<=j;++m)
                arb_addmul(BS[j*d+h],B[j*d+m],S[m*d+h],p);
        }
        solve(L,col,d,p,true);
        for(int i=0;i<d;++i) result[i]=col[i];
        for(int h=0;h<d;++h) {
            // Only the lower triangle of -dot(C) enters the output.
            // Back substitution for these rows needs this suffix alone.
            for(int i=h;i<d;++i) {
                col[i]=BS[i*d+h]+BS[h*d+i];
                arb_addmul(col[i],v[i],u[h],p); arb_addmul(col[i],u[i],v[h],p);
                for(int m=i;m<d;++m) arb_addmul(col[i],E[m*d+i],C[m*d+h],p);
            }
            solve(L,col,d,p,true,h);
            for(int i=h;i<d;++i) {
                const int off=d+i*(i+1)/2+h;
                result[off]=col[i];
                if(i==h) {
                    arb_mul(result[off],result[off],L[i*d+i],p);
                    arb_submul(result[off],C[i*d+i],E[i*d+i],p);
                }
            }
        }
        return result;
    }
};
