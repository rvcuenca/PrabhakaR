// Diagnostics for point derivatives. All calculations use the same working
// precision and the original Arb enclosures, before output conversion.
// Congruence with an invertible triangular matrix preserves inertia.
// An ambiguous pivot cannot be used to establish a sign.
void reconcile_hessian(Vec& H,int k,const Inputs& s) {
    for(int j=0;j<k;++j) {
        s.check_budget();
        for(int i=0;i<j;++i) {
            Real& x=H[i+j*k];
            Real& y=H[j+i*k];
            if(!arb_is_finite(x) || !arb_is_finite(y))
                throw Failure{"PRECISION_LIMIT","nonfinite Hessian enclosure"};
            if(!arb_overlaps(x,y))
                throw Failure{"INTERNAL_ERROR","disjoint mixed partial enclosures"};
            // Either ball encloses the same partial. Retain the tighter one.
            if(mag_cmp(arb_radref(&x.value),arb_radref(&y.value))<=0) y=x;
            else x=y;
        }
    }
}
List curvature(const Vec& H,int k,const Inputs& s) {
    int pos=0,neg=0;
    if(k<=128) {
        // Symmetric elimination on the lower triangle. No rounding of
        // a midpoint or numerical threshold is used for a pivot sign.
        Vec A=H;
        for(int j=0;j<k;++j) {
            Rcpp::checkUserInterrupt();
            s.check_budget();
            const Real& pivot=A[j+k*j];
            if(!arb_is_finite(pivot)) break;
            if(arb_is_positive(pivot)) ++pos;
            else if(arb_is_negative(pivot)) ++neg;
            else break;
            for(int i=j+1;i<k;++i) {
                Real t=A[i+k*j]/pivot;
                for(int l=i;l<k;++l) arb_submul(A[l+k*i],t,A[l+k*j],pivot.bits);
            }
        }
    }
    const char* status=k>128 ? "size_limit" :
        pos==k ? "positive_definite" : neg==k ? "negative_definite" :
        pos && neg ? "indefinite" : "inconclusive";
    return List::create(_["classification"]=status,_["positive_pivots"]=pos,
                        _["negative_pivots"]=neg,_["remaining"]=k-pos-neg);
}
