// Ordinary all-geometry refinement. See inst/ordinary-tree.md.
extern "C" void* pn_vx_open(double*,int,int,int) noexcept;
extern "C" void pn_vx_close(void*) noexcept;
extern "C" int pn_vx_solve38(void*,double,double,double,int,double,double*) noexcept;
extern "C" int pn_vx_solve36(void*,double,double,double,int,double,double*) noexcept;
extern "C" int pn_vx_solve(void*,double,double,double,int,double,double*) noexcept;
namespace pn_value { namespace { namespace ordinary {
#ifdef PN_O_TRACE
static thread_local std::FILE *transcript=nullptr;
#define PN_TRACE(...) do{if(transcript)std::fprintf(transcript,__VA_ARGS__);}while(0)
#else
#define PN_TRACE(...) ((void)0)
#endif
const double none=-1.e100;
#include "ordinary_bands.h"
double angle(double a,double r,double l,double h,int n,double d){
    double R=INFINITY,S=-INFINITY,g=INFINITY,G=-INFINITY,J=-INFINITY;
    for(auto& t:bands)if(t[1]>l&&t[0]<h){
        R=std::min(R,t[2]);S=std::max(S,t[3]);g=std::min(g,t[4]);
        G=std::max(G,t[5]);J=std::max(J,t[6]);
    }
    ensure(R<=S&&g<=G&&std::isfinite(J));
    Ball A=Ball(a)+r,q0=A*(1-Ball(h)),q1=A*(1-Ball(l));
    Ball Q=1+(A+d*.5)*(1-Ball(l)),ps=psi(1+Q),D=ps-(Ball(S)+R)/2+.5;
    auto V=[&](Ball c){return Q*(ps-c)*(ps-c)+1+4*expr(c-2);};
    auto K=[&](Ball z){return z*(1+2*(logr(z)-D));};
    Ball B=large(K(q0),K(q1))+.5*(1+1/(Ball(l)*l))+J+large(0,large(G,(1-Q)*g))
            +large(V(D+R),V(D+S));
    Ball dt=(Ball(h)-l)/(1-Ball(h));
    double cap=(n*large(0,B)*dt*dt/8).up();
    PN_TRACE("U %.17g %.17g %.17g %.17g %.17g\n",a,r,l,h,cap);
    return cap;
}
#include "ordinary_angle.h"
#include "axis31.h"
#include "ratio31.h"
#include "high31.h"
#include "alpha31.h"
#include "radial31.h"
#include "inverse36.h"
struct Knot {
    Ball loss;
    double lower;
    bool tried=false;
    int code=-1;
    double vertex_low=0,vertex_high=0,iterations=0;
    bool checked36=false; // batch-local, never an input to a proof inequality
};
struct Span {double lo,x,y,charge;};
struct Column {
    bool sharp=false,interior=false;
    std::vector<Span> spans;
    double a,r,student,link=none,base=none,lo=0,x=0,y=0,charge=0;
    std::map<double,Knot> points;
    std::map<std::pair<double,double>,double> penalties;
    Ball tail;BV weights;
    int n,d;
    // For a restricted alpha interval both faces must already be knots.
    // Points strictly left of the interval can still supply transport.
    Span profile(double left,double right){
        bool record=interior && left==.125 && right==.96875;
        if(record)spans.clear();
        double best=-INFINITY,lo=INFINITY,x=0,y=0,charge=0;
        for(auto i=points.begin();i!=points.end();++i){
            auto j=std::next(i);if(j==points.end())break;
            if(i->first>=right)break;
            best=std::max(best,(i->second.lower+i->second.loss).down());
            if(i->first<left)continue;
            double u=(Ball(best)-j->second.loss).down();
            if(i->second.tried&&j->second.tried){
                auto key=std::make_pair(i->first,j->first);
                if(!penalties.count(key)){
                    double price=angle(a,r,key.first,key.second,n,d);
                    if(sharp)price=std::min(price,sharp_angle(a,r,key.first,key.second,n,d));
                    if(interior){
                        price=std::min(price,alpha31(a,r,key.first,key.second,n,d));
                        price=std::min(price,radial31(a,r,key.first,key.second,n,d));
                    }
                    ensure(price>=0);
                    penalties[key]=price;
                }
                double edge=std::min(i->second.lower,j->second.lower);
                double cost=penalties.at(key);
                Ball penalty;
                if(cost>0){
                    Ball diff=Ball(std::max(i->second.lower,j->second.lower))-edge;
                    Ball excess=large(0,4*Ball(cost)-diff);
                    penalty=excess*excess/(16*Ball(cost));
                }
                u=std::max(u,(Ball(edge)-penalty).down());
            }
            if(record)spans.push_back({u,i->first,j->first,0});
            if(u<lo){
                lo=u;x=i->first;y=j->first;
                charge=(j->second.loss-i->second.loss).up();
            }
        }
        ensure(std::isfinite(lo));
        return {lo,x,y,charge};
    }
    void update(){
        auto v=profile(.125,.96875);
        lo=v.lo;x=v.x;y=v.y;charge=v.charge;
    }
    Span range(double left,double right){
        if(left==.125 && right==.96875)return {lo,x,y,charge};
        ensure(points.count(left)&&points.count(right));
        return profile(left,right);
    }
};
struct Cell{
    int id,focus;
    double a,b,r,s,lower,ca,cr;
    Column *pt[4];
    double l[4];
    double left=.125,right=.96875;
    int age=0;
    bool operator<(const Cell& other) const {
        return lower>other.lower || (lower==other.lower && id>other.id);
    }
};
struct Native{
    void* h;
    Native(double*x,int n,int d,int bits):h(pn_vx_open(x,n,d,bits)){ensure(h);}
    ~Native(){pn_vx_close(h);}
    Native(const Native&)=delete;
};
struct Search {
    linked::Work &W;
    const Budget &timer;
    Native &native;
    int n,d;
    Ball p;
    double beta,student,goal;
    const double *tab;
    BV coeff;
    std::map<double,double> st;
    std::map<std::pair<double,double>,Column> cache;
    std::priority_queue<Cell> heap;
    bool accelerated=false,interior=false,sharp36=false,sharp38=false;
    double reserve=0;
    int serial=0,direct=0,reuse=0,refused=0;
    long long steps=0;
    Search(linked::Work& w,Native& vx,double be,double stu,double u,const double *prior):
         W(w),timer(w.time),native(vx),n(w.n),d(w.d),p(d*.5),beta(be),student(stu),goal(u),tab(prior){
        Ball t=1;BV y;
        for(int i=0;i<=8;i++){y.push_back(t);t=t*p/(i+1);}
        for(int j=0;j<=8;j++){
            Ball z;for(int i=0;i<=8-j;i++)z+=y[i];
            coeff.push_back((j%2?-1:1)*y[j]*z);
        }
    }
    BV factor(double a,double r){
        Ball k=p+a,t=1;BV b(9);
        for(int i=0;i<=8;++i){
            int bin=1;
            for(int j=0;j<=i;++j){
                b[j]+=t*(j%2?-bin:bin);
                bin=bin*(i-j)/(j+1);
            }
            t=t*p*(k+i)*(k+r)/((i+1)*k*(k+r+i));
        }
        return b;
    }
    Ball charge(Ball A,double t,const BV& coeff){
        Ball z=gamlog(1+A*t);
        for(int j=0;j<=8;j++)z=z-coeff[j]*gamlog(1+(A+p+j)*t);
        return n*z;
    }
    double beta_ref(Ball A,double a,double t){
        Ball s=(A+p)*t;
        Ball b=gamlog(s),c=gamlog(s+t);
        Ball q=expr(gamlog(s+2*t)-2*c+b)-1;
        if(!q.positive())return none;
        Ball D=1/q-(a+p);
        if(D.down()<.03125||D.up()>32.)return none;
        Ball L=gamlog(A*t)+p*c-(p+1)*b;
        Ball x=a+D;
        Ball R=gamlog(x)+p*logr(x+p)-gamlog(x+p);
        return (beta-n*(L-R)).down();
    }
    void insert(Column &v,double t){
        Ball A=Ball(v.a)+v.r;
        Ball z=charge(A,t,v.weights);
        double b=beta_ref(A,v.a,t);
        double low=(Ball(v.base)-z).down();
        if(b!=none)low=std::max(low,b);
        v.points.emplace(t,Knot{z,low,false});
        PN_TRACE("P %.17g %.17g %.17g %.17g %.17g %.17g\n",v.a,v.r,t,z.up(),b,low);
    }
    // Binary checkpoint fields contain no raw Arb pointers. Rebuild
    // transcendental charges only on first access to a resumed column.
    void thaw(Column &v){
        if(!v.weights.empty())return;
        Ball A=Ball(v.a)+v.r,z=0-logr(A);
        for(int j=0;j<=8;j++)z+=coeff[j]*logr(A+p+j);
        v.tail=n*z+charge(A,.96875,coeff);
        v.weights=factor(v.a,v.r);
        for(auto &k:v.points)k.second.loss=charge(A,k.first,v.weights);
        v.sharp=accelerated;v.interior=interior;
        if(accelerated && !v.points.empty())v.update();
    }
    Column* get(double a,double r){
        auto key=std::make_pair(a,r);
        auto it=cache.find(key);
        if(it!=cache.end()){++reuse;thaw(it->second);return &it->second;}
        timer.poll();
        auto &v=cache[key];v.a=a;v.r=r;
        if(!st.count(a)){
            double s=student;
            try{s=std::max(s,a==.5?W.C.cost.lo:endpoint(W.D,a,&W.C,timer).cost.lo);}
            catch(const Numerical&){}
            st[a]=s;PN_TRACE("S %.17g %.17g\n",a,s);
        }
        Ball A=Ball(a)+r;
        v.student=st[a];thaw(v);Ball z=0-logr(A);
        for(int j=0;j<=8;j++)z+=v.weights[j]*logr(A+p+j);
        v.base=(v.student-n*z).down();v.n=n;v.d=d;
        Ball t=Ball(a)/A;
        if(t.down()>=1./128 && t.up()<=127./128){
            try{
                v.link=linked::vertex(W,a,t.down(),&t).lo;
                v.base=std::max(v.base,v.link);
                PN_TRACE("L %.17g %.17g %.17g\n",a,r,v.link);
            }catch(const Numerical&){}
        }
        for(double al:{.125,.375,.625,.8125,.9375,.96875})insert(v,al);
        v.update();return &v;
    }
    bool refine(Column &v,double x=0,double y=0){
        if(x==0){x=v.x;y=v.y;}
        if(v.points.at(x).tried&&!v.points.at(y).tried&&y-x<=.0625)x=y;
        else if(v.points.at(x).tried){
            double c=(x+y)*.5;
            if(c<=x||c>=y)return false;
            x=c;insert(v,x);
        }
        timer.poll();
        auto &t=v.points.at(x);ensure(!t.tried);t.tried=true;double u[5]={};++direct;
        int rc=sharp38 ? pn_vx_solve38(native.h,v.a,v.r,x,640,1.e-8,u) : sharp36 ? pn_vx_solve36(native.h,v.a,v.r,x,640,1.e-8,u) :
            pn_vx_solve(native.h,v.a,v.r,x,accelerated?320:220,accelerated?std::max(1.e-8,std::min(.08,reserve*50)):.08,u);
        t.checked36=sharp36;
        t.code=rc;
        if(rc==0){
            ensure(std::isfinite(u[0])&&std::isfinite(u[1])&&u[0]<=u[1]);
            ensure(u[2]>=1 && u[2]<=10000 && u[2]==std::floor(u[2]));
            ensure(t.lower<=u[1]);
            t.vertex_low=u[0];t.vertex_high=u[1];t.iterations=u[2];
            t.lower=std::max(t.lower,u[0]);steps+=int(u[2]);
            PN_TRACE("V %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",v.a,v.r,x,u[0],u[1],u[2],u[3],u[4]);
        }else{
            ++refused;
            PN_TRACE("F %.17g %.17g %.17g %d\n",v.a,v.r,x,rc);
        }
        v.update();return true;
    }
    // For every alpha >= 1/8, C'' dominates the exact normalization curvature.
    Ball C(double x,double D){return gamlog(x)-gamlog(.125*(Ball(x)+D));}
    Ball g(double x,double D){return psi(x)-.125*psi(.125*(Ball(x)+D));}
    double log_chord(double a,double l,double h,double u,double v){
        Ball k=a+p,x=k+l,z=Ball(a)+l;
        Ball L=(k+1+expr(k*(logr(k+1)-1)-gamlog(k))/l)*expr((0-Ball(l))*logr(k+1));
        ensure((L-1).positive());
        Ball H=psi(k+h)+a/(z*z)+.578+h*(1/x+1/(x*x))+k/(x*x)
               -logr(1-expr(-1))+L*logr(L)/(L-1);
        Ball w=logr(Ball(h)/l),c=Ball(n)*h*H*w*w;
        ensure(c.positive());
        Ball t=large(0,small(1,.5+(Ball(u)-v)/c));
        return small(u-c*t*t/2,v-c*(1-t)*(1-t)/2).down();
    }
    double chord(double a,double b,double u,double v,double D,double &cost,double L=-1){
        // A latent beta mixture gives a uniform lower bound on the
        // variance discarded by the original shape interpolation.
        bool stronger=accelerated && L>0;
        auto value=[&](double x){
            Ball k=p+x;
            return stronger?C(x,D)+gamlog(k+L)-gamlog(k):C(x,D);
        };
        auto slope_at=[&](double x){
            Ball k=p+x;
            return stronger?g(x,D)+psi(k+L)-psi(k):g(x,D);
        };
        Ball c=value(a),h=value(b);
        Ball slope=(h-c-(Ball(v)-u)/n)/(Ball(b)-a);
        auto approx=[](double x){
            double z=0;while(x<8){z-=1/x;x++;}
            double u=1/(x*x);return z+std::log(x)-.5/x-u*(1./12-u*(1./120-u/252));
        };
        double l=a,r=b,t=std::sqrt(l*r);double proposal=slope.down();
        for(int j=0;j<22;j++){
            if(approx(t)-.125*approx(.125*(t+D))+(stronger?approx(t+d*.5+L)-approx(t+d*.5):0)<proposal)l=t;else r=t;t=(l+r)*.5;
        }
        Ball ct=value(t),gt=slope_at(t);
        double low=small(u+n*(ct+gt*(Ball(a)-t)-c),v+n*(ct+gt*(Ball(b)-t)-h)).down();
        cost=std::max(0.,std::min(u,v)-low);return low;
    }
    #include "interior31.h"
    double from_slabs(double a,double b,double r){
        double ans=INFINITY;
        for(int i=0;i<96;i++)if(a<=tab[96+i]&&b>=tab[i]){
            double f=tab[384+i],h=tab[576+i],g=tab[768+i];
            if(h>=0&&r>=h)f=std::max(f,tab[672+i]);
            if(g>=0&&(Ball(r)+Ball(1)/31).down()>=g)f=std::max(f,tab[864+i]);
            ans=std::min(ans,f);
        }
        ensure(std::isfinite(ans));return ans;
    }
    Cell build(double a,double b,double r,double s,int parent,double old,
               double al=.125,double ah=.96875,Choice31 *choice=nullptr){
        ensure(serial<10000000);
        Cell c{};c.a=a;c.b=b;c.r=r;c.s=s;c.id=serial++;
        c.left=al;c.right=ah;
        int j=0;
        for(double x:{a,b})for(double y:{r,s}){
            c.pt[j]=get(x,y);auto &v=*c.pt[j];
            bool changed=false;
            for(double t:{al,ah})if(!v.points.count(t)){insert(v,t);changed=true;}
            if(changed)v.update();
            c.l[j]=v.range(al,ah).lo;j++;
        }
        double left,right;
        double u=chord(r,s,c.l[0],c.l[1],a,left),v=chord(r,s,c.l[2],c.l[3],b,right);
        auto side=[&](double &h,double &cost,int j){
            if(s<=1)h=std::max(h,log_chord(j==0?a:b,r,s,c.l[j],c.l[j+1]));
            cost=std::max(0.,std::min(c.l[j],c.l[j+1])-h);
            double t=(c.l[j+1]+c.pt[j+1]->tail-c.pt[j]->tail).down();
            if(t>h){h=t;cost=std::max(0.,c.l[j+1]-t);return j+1;}
            return c.l[j+1]<c.l[j]?j+1:j;
        };
        int i=side(u,left,0),j2=side(v,right,2);
        c.cr=(u<=v?left:right);c.focus=u<=v?i:j2;
        double z=chord(a,b,u,v,s,c.ca,r);
        c.lower=std::max({z,from_slabs(a,b,r),old});
        if(interior)combine31(c,choice);
        PN_TRACE("C %d %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",c.id,parent,a,b,r,s,c.lower,c.l[0],c.l[1],c.l[2],c.l[3]);
        (void)parent;
        return c;
    }
    void push(double a,double b,double r,double s,int parent,double old){
        heap.push(build(a,b,r,s,parent,old));
    }
    void run(int cap,double *out){
        push(.5,32,.03125,256,-1,-INFINITY);
        while(direct<cap && serial<cap*10 && heap.top().lower<goal){
            timer.poll();
            Cell c=heap.top();heap.pop();
            int j=c.focus;
            auto &w=*c.pt[j];
            bool stale=false;for(int i=0;i<4;i++)stale|=c.pt[i]->lo>c.l[i];
            double err=std::max(0.,goal+1.-w.lo);
            double ax=std::max(c.ca,c.cr);
            if(stale||(err>ax*.7&&refine(w))){
                push(c.a,c.b,c.r,c.s,c.id,c.lower);
            }else if(ax<.00001 ? c.b/c.a>=c.s/c.r : c.ca>c.cr){
                double m=std::sqrt(c.a*c.b);
                ensure(m>c.a&&m<c.b);
                push(c.a,m,c.r,c.s,c.id,c.lower);push(m,c.b,c.r,c.s,c.id,c.lower);
            }else{
                double m=std::sqrt(c.r*c.s);
                ensure(m>c.r&&m<c.s);
                push(c.a,c.b,c.r,m,c.id,c.lower);push(c.a,c.b,m,c.s,c.id,c.lower);
            }
        }
        Cell c=heap.top();out[0]=c.lower;out[1]=direct;out[2]=reuse;out[3]=refused;
        out[4]=steps;out[5]=cache.size();out[6]=heap.size();
        out[7]=c.a;out[8]=c.b;out[9]=c.r;out[10]=c.s;out[11]=serial;
        int i=c.focus;out[12]=c.pt[i]->x;out[13]=c.pt[i]->y;
        out[14]=W.vertices;
    }
};
#include "ordinary_resume.h"
#undef PN_TRACE
}}}
extern "C" int pn_refine(double* X,int n,int d,int bits,int cap,double seconds,double beta,
    double stu,double upper,double gap,const double*tab,double*out) noexcept{
    using namespace pn_value;
    try{
        ensure(X&&tab&&out&&d>=1&&d<=8&&n>d+1&&n<=1000&&bits>=128&&bits<=1024&&cap>=1&&cap<=50000);
        ensure(std::isfinite(beta)&&std::isfinite(stu)&&std::isfinite(upper)&&seconds>0&&gap>0&&gap<=3);
        prec=bits;Budget timer(seconds);Design design(X,n,d);linked::Work W(design,timer);
        DV y(n*d);for(int i=0;i<n;i++)for(int j=0;j<d;j++)y[i*d+j]=X[i+j*n];
        ordinary::Native vx(y.data(),n,d,bits);
        ordinary::Search search(W,vx,beta,stu,(Ball(upper)-gap+std::min(.00001,gap*.01)).up(),tab);
        search.run(cap,out);timer.poll();return 0;
    }catch(const Timeout&){return 2;}catch(...){return 4;}
}
#ifdef PN_O_TRACE
extern "C" int pn_set_trace(const char* path){
    auto &h=pn_value::ordinary::transcript;
    if(h){std::fclose(h);h=nullptr;}
    if(*path){h=std::fopen(path,"w");if(!h)return 1;}
    return 0;
}
#endif


// Internal ABI. The bridge owns each vector. No buffer changes until
// the batch (including both children of every split) has completed.
int pn_ordinary_resume(double* X,int n,int d,int bits,int cap,double seconds,
        double beta,double stu,double upper,double gap,const double* tab,double* out,
        std::vector<double>& nodes,std::vector<double>& columns,
        std::vector<double>& knots,std::vector<double>& meta,bool fair,bool legacy,int accel) noexcept{
    using namespace pn_value;
    try{
        ensure(X&&tab&&out&&d>=1&&d<=8&&n>d+1&&n<=1000&&bits>=128&&bits<=1024);
        ensure(cap>=0&&cap<=1000000&&std::isfinite(seconds)&&seconds>0);
        ensure(std::isfinite(beta)&&std::isfinite(stu)&&std::isfinite(upper));
        ensure((gap>=0&&gap<=3)||gap==-1);
        ensure(FLT_EVAL_METHOD==0&&std::fegetround()==FE_TONEAREST);
        auto f=[](double a){return std::isfinite(a);};
        ensure(std::all_of(X,X+n*d,f)&&std::all_of(tab,tab+960,f));
        prec=bits;Budget timer(seconds);Design design(X,n,d);linked::Work W(design,timer);
        DV y(n*d);for(int i=0;i<n;i++)for(int j=0;j<d;j++)y[i*d+j]=X[i+j*n];
        ordinary::Native vx(y.data(),n,d,bits);
        double goal=gap<0?upper:(Ball(upper)-gap+std::min(.00001,gap*.01)).up();
        ordinary::Session s(W,vx,beta,stu,goal,tab);
        s.accelerated=accel;s.interior=accel>=2;s.sharp36=accel>=3;s.sharp38=accel==4;s.reserve=gap*.02;
        s.load(nodes,columns,knots,meta);
        s.advance(cap,fair,legacy,gap<0,gap==0);
        s.save(nodes,columns,knots,meta,out);
        return 0;
    }catch(const Timeout&){return 2;}
     catch(const std::bad_alloc&){return 6;}
     catch(...){return 4;}
}
