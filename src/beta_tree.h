// Global profile over the full beta rectangle. See inst/beta-proof.md.
#include "beta_vertex.h"
#include <set>
namespace pn_value {
namespace {
namespace betatree {
struct Cell {
    double a,b,l,h,lower;
    bool in_a;
    bool operator<(const Cell& o)const{return lower>o.lower;}
};
struct Search {
    bv::Solver& s;
    const Budget& timer;
    std::map<std::pair<double,double>,double> table;
    // An opt-in resumption can reprice old vertices with the same
    // validated solver at a tighter stopping criterion. This set is
    // local to one call. An old corner is retried at most once per batch.
    bool sharpen=false;
    std::set<std::pair<double,double>> retried;
    std::priority_queue<Cell> heap;
    double best=INFINITY,aa=0,delta=0;
    DV weights;
    int vertices=0,iterations=0,determinant=0;
    Search(bv::Solver& solver,const Budget& t):s(solver),timer(t),weights(solver.n){}
    double vertex(double a,double d){
        timer.poll();
        auto key=std::make_pair(a,d);
        auto it=table.find(key);
        if(sharpen){
            if(!retried.insert(key).second)return table.at(key);
        }else if(it!=table.end())return it->second;
        s.kernel(a,d);
        double out[8]={};DV w(s.n);
        bool branch=sharpen&&s.n<=12&&s.d<=2;
        bool det=!branch&&((a<.625&&d>1.6)||(a<1.1&&d>2.65));
        if(!det){
            s.stationary(out,w.data(),2300,sharpen?1.e-14:.001,branch);iterations+=int(out[2]);
        }
        if(det||out[1]-out[0]>.1){
            ++determinant;double alt[8]={};DV w2(s.n);
            s.determinant(alt,w2.data());
            if(det||alt[0]>out[0]){
                std::copy(alt,alt+8,out);w.swap(w2);
            }
        }
        ensure(std::isfinite(out[0])&&std::isfinite(out[1])&&out[0]<=out[1]);
        if(out[1]<best){best=out[1];aa=a;delta=d;weights=w;}
        ++vertices;
        if(it!=table.end()){
            it->second=std::max(it->second,out[0]);
            return it->second;
        }
        table.emplace(key,out[0]);
        return out[0];
    }
    double line(double a,double b,double l,double h,double other,double& cost){
        Ball c0=shape(a,other),c1=shape(b,other),n=s.n;
        cost=(n*(c0+c1-2*shape((a+b)*.5,other))).up();
        Ball slope=(c1-c0-(Ball(h)-l)/n)/(Ball(b)-a);
        double u=a,v=b,m=0;
        Ball grad;
        for(int i=0;i<8;++i) {
            m=(u+v)*.5;grad=psi(m)-psi(Ball(m)+other);
            if(arb_lt(grad.v,slope.v))u=m;else v=m;
        }
        Ball C=shape(m,other);
        return small(Ball(l)+n*(C-c0+grad*(Ball(a)-m)),
                     Ball(h)+n*(C-c1+grad*(Ball(b)-m))).down();
    }
    Cell build(double a,double b,double l,double h,double parent){
        double floors[2],ca=0,cd=0;int idx=0;
        for(double x: {a,b}){
            double left=vertex(x,l),right=vertex(x,h);
            double w=line(l,h,left,right,x,cd);
            if(h<=1.){
                Ball z=Ball(x)+l,p=s.d*.5;
                Ball H=s.n*Ball(h)*(psi(z+p)-psi(z)+1/(Ball(x)+p));
                Ball dl=logr(Ball(h)/l),r=H*dl*dl;
                ensure(r.positive());
                Ball t=large(0,small(1,.5-(Ball(right)-left)/r));
                Ball y=small(Ball(left)-r*t*t/2,Ball(right)-r*(1-t)*(1-t)/2);
                w=std::max(w,y.down());cd=std::min(cd,(r/4).up());
            }
            floors[idx++]=w;
        }
        double v=line(a,b,floors[0],floors[1],h,ca);
        return {a,b,l,h,std::max(v,parent),ca>=cd};
    }
    void solve(int cap,double* out,double* w){
        const double ax[]={.5,.625,32},dx[]={1./32,1.6,2.55,32};
        for(int j=0;j<2;++j)for(int i=0;i<3;++i)
            heap.push(build(ax[j],ax[j+1],dx[i],dx[i+1],-INFINITY));
        vertex(1,8);
        for(;;){
            timer.poll();
            Cell top=heap.top();ensure(top.lower<=best);
            if((Ball(best)-top.lower).up()<.00999 || vertices+2>cap) {
                out[0]=top.lower;out[1]=best;out[3]=aa;out[4]=delta;
                out[5]=vertices;out[6]=iterations;out[7]=determinant;out[8]=s.cut;
                out[9]=heap.size();out[10]=top.a;out[11]=top.b;out[12]=top.l;out[13]=top.h;
                std::copy(weights.begin(),weights.end(),w);return;
            }
            Cell x,y;
            if(top.in_a) {
                double m=std::sqrt(top.a*top.b);ensure(top.a<m&&m<top.b);
                x=build(top.a,m,top.l,top.h,top.lower);
                y=build(m,top.b,top.l,top.h,top.lower);
            } else {
                double m=std::sqrt(top.l*top.h);ensure(top.l<m&&m<top.h);
                x=build(top.a,top.b,top.l,m,top.lower);
                y=build(top.a,top.b,m,top.h,top.lower);
            }
            heap.pop();heap.push(x);heap.push(y);
        }
    }
};
}
}
}
extern "C" int pn_beta_price(double*,int,int,int,double*,double*,double*,double*) noexcept;
extern "C" void pn_beta_box(double* X,int n,int d,int bits,int limit,double seconds,
                          double* out,double* mu,double* omega,int* status) noexcept {
    using namespace pn_value;
    Budget time(seconds);*status=3;
    try {
        if(n<=d+1||n>1000||d<1||d>8||bits<128||bits>1024||limit<13||
           seconds<=0||!std::isfinite(seconds)||FLT_EVAL_METHOD!=0||
           std::fegetround()!=FE_TONEAREST)return;
        prec=bits;
        DV x(n*d),w(n);
        for(int i=0;i<n;++i)for(int j=0;j<d;++j){
            double z=X[i+n*j];ensure(std::isfinite(z));x[i*d+j]=z;
        }
        Design data(X,n,d);
        Proposal trial=data.propose(.5,true,time);
        // The leverage tests independently check the supplied weights.
        bv::Solver s(x.data(),n,d,bits,trial.w.data());
        betatree::Search search(s,time);
        search.solve(limit,out,w.data());time.poll();
        *status=pn_beta_price(X,n,d,bits,out,w.data(),mu,omega);
        time.poll();
    } catch(int code){*status=4;out[14]=code;}
      catch(const Timeout&){*status=2;}
      catch(const Numerical&){*status=4;}
      catch(...){*status=5;}
}
