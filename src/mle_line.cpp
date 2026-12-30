// Critical Student comparison on the line. All decisions are over Q.
// The analytic inputs are ET sections 2-3, SC section 2 and ER section 13.
#include <Rcpp.h>
#include <gmp.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpz.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace pn_exact_line {
using Rcpp::List;
using Rcpp::Named;
using Rcpp::CharacterVector;
using std::vector;
using std::string;

struct Stop { string reason; };
void require(bool yes) {
    if (!yes) throw std::logic_error("inconsistent line certificate");
}
// The meter covers retained integer operands and coefficients between
// FLINT operations. Scratch space inside FLINT is separate. Restore the
// previous meter on scope exit, including exceptions.
thread_local unsigned bit_limit = 0;
struct Budget {
    unsigned previous = bit_limit;
    explicit Budget(unsigned bits) { bit_limit = bits; }
    ~Budget() { bit_limit = previous; }
};
void guard(unsigned long long bits) {
    if (bits > bit_limit) throw Stop{"max_bits"};
}
void check(const fmpq_t a) {
    guard(fmpz_bits(fmpq_numref(a)));
    guard(fmpz_bits(fmpq_denref(a)));
}
struct Q {
    fmpq_t a;
    Q() { fmpq_init(a); }
    Q(int i, int j=1) : Q() {
        require(j>0);
        fmpq_set_si(a,i,j);
        check(a);
    }
    static Q binary(double x) {
        Q z;
        mpq_t tmp;
        mpq_init(tmp);
        mpq_set_d(tmp,x);
        fmpq_set_mpq(z.a,tmp);
        mpq_clear(tmp);
        check(z.a);
        return z;
    }
    Q(const Q& x) : Q() { fmpq_set(a,x.a); }
    Q(Q&& x) noexcept : Q() { fmpq_swap(a,x.a); }
    ~Q(){ fmpq_clear(a); }
    Q& operator=(Q x) { fmpq_swap(a,x.a); return *this; }
    int sign() const { return fmpq_sgn(a); }
    string str() const {
        char* raw=fmpq_get_str(nullptr,10,a);
        string s(raw);
        flint_free(raw);
        return s;
    }
};
bool operator<(const Q& x,const Q& y){ return fmpq_cmp(x.a,y.a)<0; }
bool operator==(const Q& x,const Q& y){ return fmpq_equal(x.a,y.a); }
Q operator+(const Q& x,const Q& y){
    Q z; fmpq_add(z.a,x.a,y.a); check(z.a); return z;
}
Q operator-(const Q& x,const Q& y){
    Q z; fmpq_sub(z.a,x.a,y.a); check(z.a); return z;
}
Q operator*(const Q& x,const Q& y){
    Q z; fmpq_mul(z.a,x.a,y.a); check(z.a); return z;
}
Q operator/(const Q& x,const Q& y){
    require(y.sign()!=0);
    Q z; fmpq_div(z.a,x.a,y.a); check(z.a); return z;
}
Q square(const Q& x) { return x*x; }
Q power(Q x,int k){
    require(k>=0);
    Q z(1);
    for(;k;k/=2){
        if(k%2) z=z*x;
        if(k>=2) x=square(x);
    }
    return z;
}

struct Data {
    int n, m=0, N, k;
    vector<Q> rows,x;
    vector<int> w;
    Q A,s,mid;
    bool symmetric=true;
    explicit Data(const Rcpp::NumericVector& input) : n(input.size()){
        for(double v:input){
            Q q=Q::binary(v);
            if(x.empty() || x.back()<q){
                x.push_back(q);
                w.push_back(0);
            }
            require(q==x.back());
            m=std::max(m,++w.back());
            rows.push_back(q);
        }
        k=x.size();
        require(k>1);
        N=n-m;
        A=Q(m,2*N);
        s=Q(n,2*N);
        mid=(x.front()+x.back())/2;
        for(int i=0;i<n/2;++i)
            if(!(rows[i]+rows[n-1-i]==2*mid)) symmetric=false;
        if(n%2 && !(rows[n/2]==mid)) symmetric=false;
    }
    int trial_centers() const {
        // Reflected sites have identical sets of trial heights.
        return symmetric ? (k+1)/2 : k;
    }
    Q escape() const {
        Q best(0);
        for(int i=0;i<k;++i) if(w[i]==m){
            Q z(1);
            for(int j=0;j<k;++j) if(j!=i)
                z=z*power(2/square(x[i]-x[j]),w[j]);
            best=std::max(best,z);
        }
        return best;
    }
    Q height(const Q& u,const Q& v) const {
        Q t=A*v, z=power(2,n)*power(t,m);
        for(int j=0;j<k;++j)
            z=z/power(square(x[j]-u)+2*t,w[j]);
        return z;
    }
};

struct Trial {
    int centers=0, checked=0;
    Q u,v,H;
    void run(const Data& d,int limit){
        for(int i=0;i<d.trial_centers() && centers<limit;++i){
            ++centers;
            vector<Q> scatter{1};
            if(i>0) scatter.push_back(square(d.x[i]-d.x[i-1]));
            if(i+1<d.k) scatter.push_back(square(d.x[i+1]-d.x[i]));
            for(unsigned j=0;j<scatter.size();++j){
                Q t=scatter[j];
                if(std::find(scatter.begin(),scatter.begin()+j,t)!=scatter.begin()+j)
                    continue;
                Q cand=d.height(d.x[i],t);
                ++checked;
                if(H<cand) { H=cand; u=d.x[i]; v=t; }
            }
        }
    }
    List record() const {
        return List::create(Named("centers")=centers,Named("trials")=checked,
                            Named("mu")=u.str(),Named("Omega")=v.str(),
                            Named("height")=H.str());
    }
};

// ET envelope elimination. H times A^N equals R_0^(2N).
struct Transfer {
    int gaps=0, highest=0, h=0, T=0, J=0;
    bool capped=false;
    Q gap,upper,lower,minimum,excess;
    void run(const Data& d,const Q& H,int limit){
        const Q p(1,2);
        lower=H*power(d.A,d.N);
        const Q C2=(d.A+1)/d.A;
        const Q eta2(81,100);
        for(int i=d.m;i<d.n;++i){
            Q D=d.rows[i]-d.rows[0];
            for(int a=1;a+i<d.n;++a)
                D=std::min(D,d.rows[a+i]-d.rows[a]);
            const Q ell(d.n-i,d.n);
            require(D.sign()>0 && !(p<d.s*ell));
            // Even with infinite Q the second moment must be strict.
            if(!(p*(p+1)<ell*d.s*(d.s+1))) break;
            for(int t=10;t<=1000000;t*=10){
                ++gaps;
                Q U=power(C2*8*t/(square(D)*eta2),d.N)/power(1+t/d.s,d.n-i);
                if(!(U<lower)) continue;
                Q ratio=d.s/p;
                Q sum=1/d.s+p/(d.s*(d.s+1))-1/d.A;
                Q smallest;
                for(int j=2;j<=limit;++j){
                    highest=std::max(highest,j);
                    ratio=ratio*(d.s+(j-1))/(p+(j-1));
                    Q weight=ell*(1-(j*d.s+Q(j*(j-1),2))/t);
                    Q test=weight*ratio;
                    if(test<1 || (j==2 && test==1)) break;
                    if(j==2 || test<smallest) smallest=test;
                    sum=sum+weight/(d.s+j);
                    if(sum.sign()>0){
                        h=i; T=t; J=j;
                        gap=D; upper=U; minimum=smallest; excess=sum;
                        return;
                    }
                    if(j==limit) capped=true;
                }
            }
        }
    }
    List record() const {
        List z=List::create(Named("comparisons")=gaps,Named("through")=highest,
                            Named("passed")=(J>0));
        if(J){
            z["h"]=h; z["Q"]=T; z["J"]=J;
            z["eta"]="9/10"; z["gap"]=gap.str();
            z["upper"]=upper.str(); z["trial"]=lower.str();
            z["minimum_ratio"]=minimum.str(); z["excess"]=excess.str();
        }
        return z;
    }
};

// The half sample's midpoint and a quarter of its extended width
// determine a trial in raw units. A positive result excludes a central
// closed interval for every law and forces a distinct reflected winner.
struct Reflection {
    Q b,u,v,L4,M4;
    bool passed=false;
    void run(const Data& d,const Q& B) {
        const Q r=d.rows[d.n/2]-d.mid;
        require(r.sign()>0);
        b=Q(2,5)*r;
        u=(d.rows[d.n/2]+d.rows.back())/2;
        Q span=d.rows.back()-d.rows[d.n/2], step=r;
        for(int i=1;i<d.k;++i) if(d.mid<d.x[i-1])
            step=std::min(step,d.x[i]-d.x[i-1]);
        v=square((span+step)/4);
        Q product(1);
        for(const Q& x:d.rows) product=product*(1+square(x-u)/(2*v));
        L4=1/(power(12*v,2*d.n)*power(product,3));
        Q central(1);
        for(int i=0;i<d.n/2;++i)
            central=central*(square(d.rows[i]-d.mid)-square(b));
        M4=1/power(central,4);
        if(!(M4<L4)) return;
        // B = H_esc. K_A < 2A, so B_X^4 < (2A)^(4n) B^(2n/N).
        passed=power(2*d.A,4*d.n*d.N)*power(B,2*d.n)<power(L4,d.N);
    }
    List record() const {
        return List::create(Named("passed")=passed,Named("b")=b.str(),
                            Named("mu")=u.str(),Named("raw")=v.str(),
                            Named("trial4")=L4.str(),Named("central4")=M4.str());
    }
};

struct Poly {
    fmpq_poly_t a;
    Poly() { fmpq_poly_init(a); }
    explicit Poly(const Q& x) : Poly() { fmpq_poly_set_fmpq(a,x.a); }
    Poly(const Poly& p) : Poly() { fmpq_poly_set(a,p.a); }
    Poly(Poly&& p) noexcept : Poly() { fmpq_poly_swap(a,p.a); }
    ~Poly() { fmpq_poly_clear(a); }
    Poly& operator=(Poly p) { fmpq_poly_swap(a,p.a); return *this; }
    int degree() const { return fmpq_poly_degree(a); }
    unsigned bits() const {
        unsigned b=fmpz_bits(fmpq_poly_denref(a));
        for(int i=0;i<=degree();++i)
            b=std::max(b,unsigned(fmpz_bits(fmpq_poly_numref(a)+i)));
        return b;
    }
    void validate() const { guard(bits()); }
    Q coeff(int i) const {
        Q z;
        fmpq_poly_get_coeff_fmpq(z.a,a,i);
        check(z.a);
        return z;
    }
    void set(int i,const Q& q){
        fmpq_poly_set_coeff_fmpq(a,i,q.a);
        validate();
    }
    int sign_at(const Q& x) const {
        Q z;
        fmpq_poly_evaluate_fmpq(z.a,a,x.a);
        check(z.a);
        return z.sign();
    }
    CharacterVector record() const {
        const int d=std::max(0,degree());
        CharacterVector v(d+1);
        for(int i=0;i<=d;++i) v[d-i]=coeff(i).str();
        return v;
    }
};
bool operator==(const Poly& l,const Poly& r){ return fmpq_poly_equal(l.a,r.a); }
Poly operator+(const Poly& l,const Poly& r){
    Poly z; fmpq_poly_add(z.a,l.a,r.a); z.validate(); return z;
}
Poly operator-(const Poly& l,const Poly& r){
    Poly z; fmpq_poly_sub(z.a,l.a,r.a); z.validate(); return z;
}
Poly operator*(const Poly& l,const Poly& r){
    Poly z; fmpq_poly_mul(z.a,l.a,r.a); z.validate(); return z;
}
Poly operator*(const Q& l,const Poly& r){
    Poly z; fmpq_poly_scalar_mul_fmpq(z.a,r.a,l.a); z.validate(); return z;
}
Poly operator%(const Poly& l,const Poly& r){
    require(r.degree()>=0);
    Poly z; fmpq_poly_rem(z.a,l.a,r.a); z.validate(); return z;
}
Poly gcd(const Poly& l,const Poly& r){
    Poly z; fmpq_poly_gcd(z.a,l.a,r.a); z.validate(); return z;
}
Poly derivative(const Poly& p){
    Poly z; fmpq_poly_derivative(z.a,p.a); z.validate(); return z;
}
Poly monic(const Poly& p){
    require(p.degree()>=0);
    Poly z; fmpq_poly_make_monic(z.a,p.a); z.validate(); return z;
}
Poly exact_div(const Poly& l,const Poly& r){
    require(r.degree()>=0);
    Poly z;
    require(fmpq_poly_divides(z.a,l.a,r.a));
    z.validate();
    require(z*r==l);
    return z;
}
Poly inverse(const Poly& v,const Poly& mod){
    Poly g,s,t;
    fmpq_poly_xgcd(g.a,s.a,t.a,v.a,mod.a);
    g.validate(); s.validate(); t.validate();
    require(g==Poly(1) && (s*v)%mod==Poly(1));
    return s;
}
Poly evaluate_mod(const Poly& p,const Poly& x,const Poly& mod){
    Poly y;
    for(int i=p.degree();i>=0;--i) y=(y*x+Poly(p.coeff(i)))%mod;
    return y;
}
Poly homogeneous(const Poly& p,const Poly& u,const Poly& v,int degree){
    Poly val(p.coeff(degree)), vp(1);
    for(int j=degree-1;j>=0;--j){
        vp=vp*v;
        val=val*u+p.coeff(j)*vp;
    }
    return val;
}
Poly variable(){
    Poly z; z.set(1,1); return z;
}
struct Matrix {
    fmpq_mat_t a;
    Matrix(int rows,int cols){ fmpq_mat_init(a,rows,cols); }
    Matrix(const Matrix&)=delete;
    ~Matrix(){ fmpq_mat_clear(a); }
    void set(int i,int j,const Q& x){ fmpq_set(fmpq_mat_entry(a,i,j),x.a); }
    Q at(int i,int j) const{
        Q x; fmpq_set(x.a,fmpq_mat_entry(a,i,j)); check(x.a); return x;
    }
};

// J consists of every finite nonfixed two-cycle, without multiplicity.
// In particular a degree change alone never discards a finite root.
struct Cycles {
    int raw=0, repeated=0, deleted=0, poles=0, fixed_count=0, j=0;
    Poly J, P, b, ell, mu, Omega;
    bool interpolate(const Poly& theta,const Poly& sum,const Poly& product) {
        const int k=J.degree()/2;
        vector<Poly> cols{Poly(1)};
        for(int i=1;i<=k;++i) cols.push_back((cols.back()*theta)%J);
        cols.push_back(sum);
        cols.push_back(product);
        Matrix in(2*k,k+3), out(2*k,k+3);
        // Clearing denominators by columns bounds each minor by
        // (k+3)! times the product of these column heights.
        unsigned long long cost=0;
        for(int v=0;v<k+3;++v){
            cost+=cols[v].bits()+6;
            guard(2*cost);
            for(int i=0;i<2*k;++i) in.set(i,v,cols[v].coeff(i));
        }
        int rank=fmpq_mat_rref(out.a,in.a);
        for(int i=0;i<2*k;++i)
            for(int v=0;v<k+3;++v) check(fmpq_mat_entry(out.a,i,v));
        if(rank!=k) return false;
        for(int i=0;i<k;++i)
            for(int v=0;v<k;++v)
                if(!(out.at(i,v)==Q(i==v))) return false;
        P.set(k,1);
        for(int i=0;i<k;++i){
            P.set(i,0-out.at(i,k));
            b.set(i,out.at(i,k+1));
            ell.set(i,out.at(i,k+2));
        }
        require(gcd(P,derivative(P)).degree()==0);
        require(evaluate_mod(P,theta,J).degree()<0);
        require(evaluate_mod(b,theta,J)==sum);
        require(evaluate_mod(ell,theta,J)==product);
        return true;
    }
    void build(const Data& d,int degree_limit){
        // F has degree k (k-1 if n=2m). Filter large generic equations
        // before composition. The possible exceptional infinity cases
        // are left to the exact calculation for k<=10.
        if(d.k>10 || (d.n!=2*d.m && d.k*d.k-d.k>degree_limit))
            throw Stop{"max_degree"};
        const Poly z=variable();
        Poly W(1),V;
        for(int i=0;i<d.k;++i){
            Poly factor=z-Poly(d.x[i]);
            V=V*factor+d.w[i]*W;
            W=W*factor;
        }
        Poly U=z*V-(2*d.m)*W;
        require(gcd(U,V).degree()==0);
        const int degree=std::max(U.degree(),V.degree());
        Poly vv=homogeneous(V,U,V,degree);
        Poly eq=homogeneous(U,U,V,degree)-z*vv;
        if(eq.degree()<0) throw Stop{"cycle_identity"};
        Poly fixed=U-z*V;
        Poly proper=exact_div(eq,fixed);
        raw=proper.degree();
        if(raw>degree_limit) throw Stop{"max_degree"};
        // Take the radical before deleting poles or repeated fixed points.
        Poly rad=exact_div(proper,gcd(proper,derivative(proper)));
        repeated=raw-rad.degree();
        Poly excluded=V*vv*fixed;
        Poly bad=gcd(rad,excluded);
        deleted=bad.degree();
        poles=gcd(rad,V*vv).degree();
        fixed_count=gcd(rad,fixed).degree();
        require(deleted==poles+fixed_count);
        J=monic(exact_div(rad,bad));
        require(gcd(J,excluded).degree()==0 && gcd(J,derivative(J)).degree()==0);
        if(J.degree()==0){ P=Poly(1); return; }
        if(J.degree()%2) throw Stop{"cycle_parity"};
        Poly f=(U*inverse(V,J))%J;
        require((evaluate_mod(U,f,J)-z*evaluate_mod(V,f,J))%J==Poly());
        Poly sum=(z+f)%J, product=(z*f)%J;
        int k=J.degree()/2;
        for(j=0;j<=k*(k-1)/2;++j){
            Poly theta=sum+j*product;
            if(interpolate(theta,sum,product)){
                mu=Q(1,2)*b;
                Omega=(1/(8*d.A))*((4*ell-b*b)%P);
                // A zero discriminant would give a fixed point.
                require(gcd(Omega,P).degree()==0);
                return;
            }
        }
        throw Stop{"separator"};
    }
    List record() const {
        return List::create(Named("degree")=raw,Named("repeated")=repeated,
                            Named("excluded")=deleted,Named("poles")=poles,
                            Named("fixed")=fixed_count,Named("cycles")=J.record(),
                            Named("j")=j,Named("polynomial")=P.record(),
                            Named("b")=b.record(),Named("ell")=ell.record());
    }
};

struct Box {
    Q lo,hi;
    Box()=default;
    explicit Box(const Q& v):lo(v),hi(v){}
    Box(const Q& l,const Q& h):lo(l),hi(h){ require(!(h<l)); }
    CharacterVector record() const { return CharacterVector::create(lo.str(),hi.str()); }
};
Box operator*(const Box& x,const Box& y){
    Q a=x.lo*y.lo,b=x.lo*y.hi,c=x.hi*y.lo,d=x.hi*y.hi;
    return Box(std::min({a,b,c,d}),std::max({a,b,c,d}));
}
Box evaluate(const Poly& p,const Box& t){
    Box z;
    for(int i=p.degree();i>=0;--i){
        z=z*t;
        Q c=p.coeff(i);
        z.lo=z.lo+c;
        z.hi=z.hi+c;
    }
    return z;
}
Box height(const Data& d,const Box& mu,const Box& scatter){
    Q a=d.A*scatter.lo,b=d.A*scatter.hi;
    require(a.sign()>0);
    Q lo=power(2,d.n)*power(a,d.m), hi=power(2,d.n)*power(b,d.m);
    for(int i=0;i<d.k;++i){
        Q l=d.x[i]-mu.hi, r=d.x[i]-mu.lo;
        Q l2=square(l), r2=square(r);
        Q low=(l.sign()*r.sign()<=0)?Q(0):std::min(l2,r2);
        lo=lo/power(std::max(l2,r2)+2*b,d.w[i]);
        hi=hi/power(low+2*a,d.w[i]);
    }
    return Box(lo,hi);
}

// With zero signs omitted the variation drop counts roots in (l,r].
// At a simple rational root we may therefore return the singleton.
struct Sturm {
    vector<Poly> seq;
    explicit Sturm(const Poly& f) : seq{f,derivative(f)}{
        require(f.degree()>0);
        while(seq.back().degree()>0){
            Poly r=seq[seq.size()-2]%seq.back();
            require(r.degree()>=0);
            Q lc=r.coeff(r.degree());
            seq.push_back((-lc.sign()/lc)*r);
        }
    }
    int changes(const Q& t) const {
        int count=0,prev=0;
        for(const Poly& p:seq){
            int s=p.sign_at(t);
            if(s==0) continue;
            if(prev*s<0) ++count;
            prev=s;
        }
        return count;
    }
    int infinity(int direction) const {
        int count=0,prev=0;
        for(const Poly& p:seq){
            int s=p.coeff(p.degree()).sign();
            if(p.degree()%2) s*=direction;
            if(prev*s<0) ++count;
            prev=s;
        }
        return count;
    }
    int roots(const Box& t) const {
        return changes(t.lo)-changes(t.hi)+(seq.front().sign_at(t.lo)==0);
    }
    Q radius() const {
        const Poly& f=seq.front();
        int exponent=0;
        for(int i=0;i<f.degree();++i){
            Q c=f.coeff(i)/f.coeff(f.degree());
            if(!c.sign()) continue;
            int bits=int(fmpz_bits(fmpq_numref(c.a)))-int(fmpz_bits(fmpq_denref(c.a)))+1;
            int order=f.degree()-i;
            if(bits>0) exponent=std::max(exponent,(bits+order-1)/order);
        }
        return power(2,exponent+1);
    }
};
struct Root {
    Box t,mu,scatter,H;
    int steps;
    bool valid=false;
    Root(Box box,int depth):t(box),steps(depth){}
    bool refine(const Poly& p,int target) {
        if(t.lo==t.hi || steps>=target) return false;
        int left=p.sign_at(t.lo);
        require(left*p.sign_at(t.hi)<0);
        do {
            Q mid=(t.lo+t.hi)/2;
            ++steps;
            int sign=p.sign_at(mid);
            if(!sign){ t=Box(mid); break; }
            if(sign==left) t.lo=mid;
            else t.hi=mid;
        } while(steps<target);
        return true;
    }
    bool enclose(const Data& d,const Cycles& c){
        scatter=evaluate(c.Omega,t);
        if(scatter.hi.sign()<0){ valid=false; return true; }
        if(scatter.lo.sign()<=0) return false;
        mu=evaluate(c.mu,t);
        H=height(d,mu,scatter);
        valid=true;
        return true;
    }
    List record() const {
        List z=List::create(Named("interval")=t.record(),Named("depth")=steps,
                            Named("Omega")=scatter.record(),Named("valid")=valid);
        if(valid){
            z["mu"]=mu.record();
            z["height"]=H.record();
        }
        return z;
    }
    List descriptor(const Data& d,const Cycles& c) const {
        return List::create(Named("family")="Student",Named("A")=d.A.str(),
                            Named("polynomial")=c.P.record(),Named("interval")=t.record(),
                            Named("mu")=c.mu.record(),Named("Omega")=c.Omega.record(),
                            Named("mu_interval")=mu.record(),Named("Omega_interval")=scatter.record());
    }
};

vector<Root> isolate(const Sturm& s,int limit){
    struct Piece { Q l,r; int vl,vr,depth; };
    const Poly& p=s.seq.front();
    Q radius=s.radius(), left=0-radius;
    int vl=s.changes(left),vr=s.changes(radius);
    require(vl==s.infinity(-1) && vr==s.infinity(1) && p.sign_at(left)*p.sign_at(radius)!=0);
    vector<Piece> stack{{left,radius,vl,vr,0}};
    vector<Root> roots;
    while(!stack.empty()){
        Piece a=stack.back(); stack.pop_back();
        if(a.vl==a.vr) continue;
        if(a.vl-a.vr==1){
            if(p.sign_at(a.r)==0){
                roots.emplace_back(Box(a.r),a.depth);
                continue;
            }
            if(p.sign_at(a.l)!=0){
                roots.emplace_back(Box(a.l,a.r),a.depth);
                continue;
            }
        }
        if(a.depth>=limit) throw Stop{"max_refine"};
        Q mid=(a.l+a.r)/2;
        int vm=s.changes(mid);
        require(a.vr<=vm && vm<=a.vl);
        stack.push_back({mid,a.r,vm,a.vr,a.depth+1});
        stack.push_back({a.l,mid,a.vl,vm,a.depth+1});
    }
    require(int(roots.size())==vl-vr);
    return roots;
}

// Eliminate only on a strict comparison. Equal surviving heights need
// either exact point values or a second proof, e.g. reflection.
struct Stationary {
    vector<Root> roots;
    vector<int> winners;
    string equality;
    bool strict=false,at_least=false,shortened=false;
    Root witness{Box(),0};
    Poly levels;
    // The multiplication matrix gives a polynomial containing every
    // height. Include the escape level. A single distinct root on the
    // combined enclosure proves equality, even for an escape tie.
    bool common_level(const Data& d,const Cycles& c,const Q& B){
        if(winners.empty()) return false;
        Box hull=roots[winners.front()].H;
        for(int i:winners){
            hull.lo=std::min(hull.lo,roots[i].H.lo);
            hull.hi=std::max(hull.hi,roots[i].H.hi);
        }
        if(!strict) require(!(B<hull.lo) && !(hull.hi<B));
        Poly den(1),num(power(2,d.n));
        for(int i=0;i<d.k;++i){
            Poly row=(Poly(square(d.x[i]))-d.x[i]*c.b+c.ell)%c.P;
            for(int j=0;j<d.w[i];++j) den=(den*row)%c.P;
        }
        for(int j=0;j<d.m;++j) num=(num*(d.A*c.Omega))%c.P;
        Poly value=(num*inverse(den,c.P))%c.P, col=value;
        int k=c.P.degree();
        Matrix M(k,k);
        unsigned long long cost=0;
        for(int j=0;j<k;++j){
            cost+=col.bits()+6;
            guard(2*cost);
            for(int i=0;i<k;++i) M.set(i,j,col.coeff(i));
            col=(col*variable())%c.P;
        }
        Poly cp;
        fmpq_mat_charpoly(cp.a,M.a);
        cp.validate();
        require(evaluate_mod(cp,value,c.P).degree()<0);
        cp=cp*(variable()-Poly(B));
        levels=exact_div(cp,gcd(cp,derivative(cp)));
        if(Sturm(levels).roots(hull)!=1) return false;
        equality="one_height_root";
        return true;
    }
    int real=0,valid=0;
    bool compare(const Data& d,const Q& B){
        winners.clear();
        valid=0;
        Q cut=B;
        for(const auto& r:roots) if(r.valid){
            ++valid;
            cut=std::max(cut,r.H.lo);
        }
        bool all_exact=true;
        for(int i=0;i<real;++i){
            const auto& r=roots[i];
            if(!r.valid || r.H.hi<cut) continue;
            winners.push_back(i);
            if(!(r.H.lo==cut && r.H.hi==cut)) all_exact=false;
        }
        if(winners.empty()) return true;
        if(all_exact){ equality="rational"; return true; }
        if(!strict) return false;
        if(winners.size()==1) return true;
        if(d.symmetric && winners.size()==2){
            auto away=[&](int i){
                const auto& m=roots[i].mu;
                return m.hi<d.mid || d.mid<m.lo;
            };
            if(away(winners[0]) && away(winners[1])){
                equality="reflection"; return true;
            }
        }
        return false;
    }
    void run(const Data& d,const Cycles& c,const Q& B,int limit){
        if(c.J.degree()==0) return;
        Sturm s(c.P);
        roots=isolate(s,limit);
        real=roots.size();
        // Refine on the same binary tree as isolation. Additional
        // refinement for readable coordinate enclosures is budgeted too.
        vector<Root> saved, previous;
        int last=0;
        bool final_block=false;
        // Check small depths first under tight integer limits. Once a
        // comparison succeeds, any optional display refinement may fail
        // without discarding the already proved maximizing slice.
        for(int depth=std::min(4,limit);;){
            if(saved.empty() && !final_block) previous=roots;
            bool ready=true, narrow=true;
            try {
                for(auto& r:roots){
                    r.refine(c.P,depth);
                    if(!r.enclose(d,c)){ ready=false; continue; }
                    if(!r.valid) continue;
                    if(!(r.H.lo<B) && (!at_least || (!strict && B<r.H.lo))){
                        witness=r;
                        at_least=true;
                        strict=B<r.H.lo;
                    }
                    if(depth<limit){
                        const Q unit=power(2,30);
                        if(1<(r.mu.hi-r.mu.lo)*unit || 1<(r.scatter.hi-r.scatter.lo)*unit)
                            narrow=false;
                    }
                }
            } catch(const Stop&){
                if(saved.empty()){
                    // On a width stop retry the final incomplete block
                    // one depth at a time. Do not skip a cheaper proof.
                    if(final_block || depth<=last+1) throw;
                    roots.swap(previous);
                    depth=last+1;
                    final_block=true;
                    continue;
                }
                roots=saved;
                shortened=true;
                require(compare(d,B));
                break;
            }
            if(ready && compare(d,B)){
                if(narrow) break;
                saved=roots;
            } else if(depth==limit){
                if(ready && common_level(d,c,B)) break;
                throw Stop{"max_refine"};
            }
            last=depth;
            depth=std::min(limit,depth+(final_block?1:std::min(64,depth)));
        }
        // Independent coverage check on the final isolators, after
        // all refinements, against the full signed variation at infinity.
        require(real==s.infinity(-1)-s.infinity(1));
        for(int i=0;i<real;++i){
            require(s.roots(roots[i].t)==1);
            if(i>0){
                const Q& a=roots[i-1].t.hi;
                const Q& b=roots[i].t.lo;
                require(a<b || (a==b && c.P.sign_at(a)!=0));
            }
        }
    }
    List record() const {
        List all;
        for(const auto& r:roots) all.push_back(r.record());
        Rcpp::IntegerVector indices;
        for(int i:winners) indices.push_back(i+1);
        List result=List::create(Named("real")=real,Named("admissible")=valid,
                                 Named("roots")=all,Named("selected")=indices,
                                 Named("equality")=equality);
        if(levels.degree()>0) result["levels"]=levels.record();
        return result;
    }
};

// A second ET transfer. Only finite winners need testing because a
// finite Student winner is already known to meet the escape bound.
// The proof consists of a complete interval partition and one exact
// bound on each cell. Search order plays no role in its verification.
struct CellTransfer {
    int visits=0;
    bool short_order=false, short_depth=false;
    struct Leaf { Q a,b,lo,hi; };
    vector<Leaf> leaves;

    // Returns false if even this relaxation cannot prove the desired
    // strict inequality. Test endpoints or bracket the unique peak.
    bool cell(const Data& d, const Q& a, const Q& b, int h, int T,
              const Q& C2, const Q& target, int refine){
        vector<Q> r,rows;
        for(int j=0;j<d.k;++j){
            Q v=square(std::max(Q(0),std::max(a-d.x[j],d.x[j]-b)))/(2*d.s);
            r.push_back(v);
            rows.insert(rows.end(),d.w[j],v);
        }
        std::sort(rows.begin(),rows.end());
        if(!rows[h].sign()) return false;
        auto slope=[&](const Q& y){
            Q z=d.N;
            for(int j=0;j<d.k;++j) z=z-d.w[j]*r[j]*y/(1+r[j]*y);
            return z.sign();
        };
        Q hi=T/(d.s*rows[h]),lo=hi;
        if(slope(hi)<0){
            lo=0;
            for(int i=0;i<std::min(80,refine);++i){
                Q mid=(lo+hi)/2;
                if(slope(mid)>0) lo=mid;
                else hi=mid;
                if(1000*hi<1001*lo) break;
            }
        }
        Q U=power(C2*hi,d.N);
        for(int j=0;j<d.k;++j) U=U/power(1+r[j]*lo,d.w[j]);
        if(!(U<target)) return false;
        leaves.push_back({a,b,lo,hi});
        return true;
    }

    bool cover(const Data& d,int h,int T,const Q& C2,const Q& target,
               int refine,int budget){
        struct Node { Q a,b; int depth; };
        vector<Node> stack;
        leaves.clear();
        for(int i=d.k-1;i>0;--i) stack.push_back({d.x[i-1],d.x[i],0});
        while(!stack.empty()){
            if(visits>=budget) throw Stop{"max_pairs"};
            ++visits;
            if((visits&63)==0) Rcpp::checkUserInterrupt();
            Node z=stack.back();
            stack.pop_back();
            if(cell(d,z.a,z.b,h,T,C2,target,refine)) continue;
            if(z.depth>=std::min(16,refine)){
                short_depth=true;
                return false;
            }
            Q mid=(z.a+z.b)/2;
            stack.push_back({mid,z.b,z.depth+1});
            stack.push_back({z.a,mid,z.depth+1});
        }
        return true;
    }

    bool run(const Data& d,const Trial& trial,const Rcpp::IntegerVector& limits,
             List& proof){
        const int order=limits[1],refine=limits[3],budget=std::min(4096,int(limits[5]));
        if(!budget) throw Stop{"max_pairs"};
        const Q p(1,2),target=trial.H*power(d.A,d.N);
        // Jensen on Gamma(A+3/2), then one gamma recurrence.
        const Q C2=(d.s+1)/d.A*square(d.s/(d.A+1));
        vector<Q> trial_r;
        for(const Q& x:d.rows) trial_r.push_back(square(x-trial.u)/(2*trial.v));
        std::sort(trial_r.begin(),trial_r.end());
        for(int h=d.m;h<d.n;++h){
            Q ell(d.n-h,d.n);
            if(!(p*(p+1)<ell*d.s*(d.s+1))) break;
            for(int T=10;T<=1000000;T*=10){
                // Trial itself lies in the superlevel, so the requested
                // count cannot hold if the trial violates it.
                if(trial_r[h]<T) break;
                Q ratio=d.s/p, sum=1/d.s+p/(d.s*(d.s+1))-1/d.A;
                for(int j=2;j<=order;++j){
                    Q b=1-(j*d.s+Q(j*(j-1),2))/(4*T);
                    if(b.sign()<=0) break;
                    Q w=ell*square(square(b));
                    ratio=ratio*(d.s+(j-1))/(p+(j-1));
                    Q test=w*ratio;
                    if(test<1 || (j==2 && test==1)) break;
                    sum=sum+w/(d.s+j);
                    if(sum.sign()>0){
                        if(!cover(d,h,T,C2,target,refine,budget)) break;
                        List cells(leaves.size());
                        for(unsigned i=0;i<leaves.size();++i){
                            const auto& c=leaves[i];
                            cells[i]=CharacterVector::create(c.a.str(),c.b.str(),
                                                              c.lo.str(),c.hi.str());
                        }
                        proof["cells"]=List::create(Named("h")=h,Named("Q")=T,
                            Named("J")=j,Named("C2")=C2.str(),Named("lower")=target.str(),
                            Named("excess")=sum.str(),Named("visits")=visits,
                            Named("partition")=cells);
                        return true;
                    }
                    if(j==order) short_order=true;
                }
            }
        }
        return false;
    }
};

struct Result {
    bool attained=false,strict=false,negative=false,exact=false,transfer=false;
    int lower=0;
    string separation,status="unresolved";
    int student_strict=NA_LOGICAL;
    List winners,proof;
    vector<string> stops;
    void stop(const string& why){
        if(std::find(stops.begin(),stops.end(),why)==stops.end()) stops.push_back(why);
    }
    void witness(bool above){
        attained=true; strict=strict||above;
        lower=std::max(lower,1);
    }
    void run(const Data& d,const Rcpp::IntegerVector& limits){
        Q B=d.escape();
        proof["escape"]=B.str();
        proof["A"]=d.A.str();
        const int centers=limits[0],moments=limits[1],degree=limits[2],refine=limits[3];
        Trial trial;
        try {
            trial.run(d,centers);
        } catch(const Stop& e){ stop(e.reason); }
        bool reflected=d.symmetric && d.n%2==0 && d.mid<d.rows[d.n/2] && !(Q(1,4)<d.A);
        if(centers<d.trial_centers()+int(reflected)) stop("max_centers");
        if(trial.checked){
            proof["trial"]=trial.record();
            if(!(trial.H<B)) witness(B<trial.H);
            if(moments<2) stop("max_moments");
            else {
                Transfer t;
                try { t.run(d,trial.H,moments); } catch(const Stop& e){ stop(e.reason); }
                proof["transfer"]=t.record();
                transfer=t.J>0;
                if(!transfer && t.capped) stop("max_moments");
            }
        }
        if(reflected && trial.centers<centers){
            try {
                Reflection r;
                r.run(d,B);
                proof["reflection"]=r.record();
                if(r.passed){
                    witness(true); lower=2;
                    separation=(2*r.b).str();
                }
            } catch(const Stop& e){ stop(e.reason); }
        }
        if(Q(1,2)<d.A){
            // AS section 10 gives the whole critical-slice answer.
            status="empty"; student_strict=false;
            proof["slice_rule"]="high_guard";
            negative=transfer;
            return;
        }
        if(d.k==2){ stop("balanced_pair"); return; }
        if(!degree) stop("max_degree");
        if(!refine) stop("max_refine");
        if(!degree || !refine) return;
        Cycles c;
        c.build(d,degree);
        proof["algebra"]=c.record();
        Stationary sta;
        try {
            sta.run(d,c,B,refine);
        } catch(const Stop& e){
            if(sta.at_least){
                witness(sta.strict);
                proof["stationary_witness"]=sta.witness.record();
            }
            stop(e.reason); return;
        }
        if(sta.shortened) stop("max_bits");
        proof["comparison"]=sta.record();
        student_strict=sta.strict;
        if(sta.winners.empty()){
            require(!attained || (!transfer && trial.H<B));
            status="empty";
            negative=transfer;
            return;
        }
        require(!strict || sta.strict || (!transfer && !(B<trial.H)));
        witness(sta.strict);
        status="exact";
        for(int i:sta.winners) winners.push_back(sta.roots[i].descriptor(d,c));
        if(limits.size()==6 && !transfer && trial.checked && !(trial.H<B) && moments>=2){
            CellTransfer cells;
            try { transfer=cells.run(d,trial,limits,proof); }
            catch(const Stop& e){ stop(e.reason); }
            if(!transfer && cells.short_order) stop("max_moments");
            if(!transfer && cells.short_depth) stop("cell_depth");
        }
        if(transfer){
            require(int(winners.size())>=lower);
            exact=true;
            lower=winners.size();
        }
    }
    List record() const {
        require(!(attained&&negative));
        List slice=List::create(Named("status")=status,
                                Named("strict")=Rcpp::LogicalVector::create(student_strict),
                                Named("winners")=R_NilValue);
        if(status!="unresolved") slice["winners"]=winners;
        List z=List::create(Named("attained")=attained,Named("strict")=strict,
                            Named("nonattained")=negative,Named("lower")=lower,
                            Named("exact")=exact,Named("winners")=R_NilValue,
                            Named("transfer")=transfer,Named("student")=slice,
                            Named("separation")=R_NilValue,Named("proof")=proof,
                            Named("stops")=Rcpp::wrap(stops));
        if(exact) z["winners"]=winners;
        if(!separation.empty()) z["separation"]=separation;
        return z;
    }
};
} // namespace pn_exact_line

// [[Rcpp::export(rng = false)]]
Rcpp::List native_mle_line(Rcpp::NumericVector x, Rcpp::IntegerVector limits) {
    using namespace pn_exact_line;
    const int caps[]={128,1024,64,4096,4194304,1000000};
    if((limits.size()!=5 && limits.size()!=6) || x.size()<2 || x.size()>1000)
        Rcpp::stop("invalid line input");
    for(int i=0;i<limits.size();++i)
        if(limits[i]<0 || limits[i]>caps[i]) Rcpp::stop("invalid line budget");
    for(int i=0;i<x.size();++i)
        if(!std::isfinite(x[i]) || (i && x[i]<x[i-1])) Rcpp::stop("invalid line order");
    if(x[0]==x[x.size()-1]) Rcpp::stop("one site on the line");
    Result result;
    if(x.size()>64) result.stop("line_rows");
    else if(!limits[4]) result.stop("max_bits");
    else {
        Budget budget(limits[4]);
        try { result.run(Data(x),limits); }
        catch(const Stop& e){ result.stop(e.reason); }
    }
    return result.record();
}
