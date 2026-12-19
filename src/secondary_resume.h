// Resumable closed shape covers, sharing the original vertex and interpolation
// solvers. The checkpoint contains binary64 numbers only, never native pointers.
// This header follows beta_tree.h in the Student certificate translation unit.
#ifndef PN_SECONDARY_RESUME_H
#define PN_SECONDARY_RESUME_H
#include <set>
namespace pn_value { namespace { namespace secondary {
using Corners=std::map<std::pair<double,double>,double>;
struct Box { double a,b,l,h; };
struct Bound { double lo; int axis; };
struct Invalid {};
inline void require(bool ok){if(!ok)throw Invalid{};}
inline bool finite_vector(const DV& x){
    return std::all_of(x.begin(),x.end(),[](double v){return std::isfinite(v);});
}
inline bool same(Box x,Box y){
    return x.a==y.a && x.b==y.b && x.l==y.l && x.h==y.h;
}
inline std::vector<Box> roots(int family){
    if(family==1)return {{.5,32,0,0}};
    if(family==2)return {{.5,32,1./128,127./128}};
    const double ax[]={.5,.625,32},dx[]={1./32,1.6,2.55,32};
    std::vector<Box> v;
    for(int j=0;j<2;++j)for(int i=0;i<3;++i)
        v.push_back({ax[j],ax[j+1],dx[i],dx[i+1]});
    return v;
}
inline double midpoint(Box x,int f,int axis){
    double a=axis==1?x.a:x.l,b=axis==1?x.b:x.h;
    double m=(axis==2&&f==2)?(a+b)*.5:std::sqrt(a*b);
    if(!(a<m&&m<b))m=(a+b)*.5;
    return a<m&&m<b?m:0.;
}
inline std::pair<Box,Box> children(Box x,int axis,double m){
    Box y=x;
    if(axis==1){x.b=m;y.a=m;}else{x.h=m;y.l=m;}
    return {x,y};
}

// Node records are append-only except for the final axis and leaf flag on a
// split. Parents are one-based, with zero denoting one of the original roots.
struct Tree {
    int f,d,n,k; // k starts the private state following the incumbent model
    const Budget& time;
    std::vector<Box> initial;
    DV nodes,state;
    std::set<std::tuple<double,double,int>> queue,divisible;
    std::set<int> oldest;
    bool fresh;
    Tree(int family,int bits,const Design& x,const Budget& tm,const DV& hist,
         const DV& vertices,const DV& info,Corners& table):
        f(family),d(x.d),n(x.n),k(5+d+d*d),time(tm),initial(roots(f)),
        nodes(hist),state(info),fresh(hist.empty()){
        int len=k+6+n+(f==3?0:2+d+d*d);
        if(fresh){
            require(vertices.empty()&&state.empty());
            state.assign(len,0.);
            state[1]=state[k+4]=INFINITY;
            state[k]=f;state[k+1]=bits;state[k+2]=n;state[k+3]=d;
            return;
        }
        require(int(state.size())==len && finite_vector(state) &&
                state[k]==f && state[k+1]==bits && state[k+2]==n && state[k+3]==d &&
                state[0]<=state[1] && .5<=state[2] && state[2]<=32 &&
                state[k+5]>=0 && state[k+5]<=state[4] && std::floor(state[k+5])==state[k+5]);
        if(f==1)require(state[3]==0.);
        if(f==2){
            Ball t=Ball(state[2])*state[3];
            require(arb_le(Ball(1./128).v,t.v)&&arb_le(t.v,Ball(127./128).v));
        }
        if(f==3)require(state[3]>=1./32&&state[3]<=32);
        for(int i=0;i<n;++i)require(state[k+6+i]>0);
        if(f!=3)require(state[k+6+n]<=state[k+7+n]);
        require(nodes.size()%9==0 && vertices.size()%3==0 &&
                finite_vector(nodes) && finite_vector(vertices));
        int count=int(nodes.size()/9),r=int(initial.size());
        require(count>=r && (count-r)%2==0 && state[4]==(count-r)/2);
        for(size_t i=0;i<vertices.size();i+=3){
            auto key=std::make_pair(vertices[i],vertices[i+1]);
            require(table.empty()||key>table.rbegin()->first);
            table.emplace_hint(table.end(),key,vertices[i+2]);
        }
        std::set<std::pair<double,double>> corners;
        if(f==3)corners.emplace(1.,8.);
        std::vector<bool> split(count,false);
        for(int i=0;i<count;++i){
            if(i%256==0)time.poll();
            Box x=box(i);
            const double* p=nodes.data()+9*i;
            require(p[0]==i+1 && x.a<x.b && (f==1? x.l==0&&x.h==0:x.l<x.h));
            require((p[7]==1||(f!=1&&p[7]==2)) && (p[8]==0||p[8]==1));
            if(i<r)require(p[1]==0 && same(x,initial[i]));
            else if((i-r)%2==0){
                require(p[1]>=1 && p[1]<=i && std::floor(p[1])==p[1]);
                int parent=int(p[1])-1;
                require(!split[parent] && nodes[9*parent+8]==0 && p[10]==p[1] &&
                        p[6]>=nodes[9*parent+6] && p[15]>=nodes[9*parent+6]);
                split[parent]=true;
                int axis=int(nodes[9*parent+7]);
                double m=midpoint(box(parent),f,axis);
                auto both=children(box(parent),axis,m);
                require(m>0 && same(x,both.first) && same(box(i+1),both.second));
            }
            for(double a:{x.a,x.b})for(double y:{x.l,x.h})corners.emplace(a,y);
            if(p[8]==1)activate(i);
        }
        for(int i=0;i<count;++i)require(split[i]==(nodes[9*i+8]==0));
        require(corners.size()==table.size());
        for(const auto& p:corners)require(table.count(p)==1);
        require(!queue.empty() && lower()==state[0]);
    }
    Box box(int i)const{
        const double* p=nodes.data()+9*i;
        return {p[2],p[3],p[4],p[5]};
    }
    double lower()const{return std::get<0>(*queue.begin());}
    auto key(int i)const{return std::make_tuple(nodes[9*i+6],nodes[9*i+2],i);}
    void activate(int i){
        queue.insert(key(i));
        // Saturated leaves remain part of the minimum, but cannot prevent
        // refinement of other cells with representable interior points.
        if(midpoint(box(i),f,1)>0. || (f!=1&&midpoint(box(i),f,2)>0.)){
            divisible.insert(key(i));
            oldest.insert(i);
        }
    }
    void append(Box x,Bound b,int parent){
        ensure(std::isfinite(b.lo));
        int i=int(nodes.size()/9);
        nodes.insert(nodes.end(),{double(i+1),double(parent+1),x.a,x.b,x.l,x.h,b.lo,double(b.axis),1.});
        activate(i);
    }
    void record(double hi,double a,double y,const DV& mu,const DV& om){
        ensure(std::isfinite(hi)&&hi>=lower());
        if(hi<state[1]){
            state[1]=hi;state[2]=a;state[3]=y;
            std::copy(mu.begin(),mu.end(),state.begin()+5);
            std::copy(om.begin(),om.end(),state.begin()+5+d);
        }
    }
    bool closed(double best)const{
        double gap=(Ball(best)-lower()).up();
        ensure(gap>=0.);
        if(f==1)return arb_le((100*Ball(gap)).v,Ball(1).v);
        return gap<(f==2?.00995:.00999);
    }
    template<class Build>
    void split(bool broad,bool fair,const Build& build){
        time.poll();
        ensure(!divisible.empty());
        int i=broad?*oldest.begin():std::get<2>(*divisible.begin());
        Box x=box(i);
        int axis=int(nodes[9*i+7]);
        if(fair && f!=1){
            double w=std::log(x.b/x.a)/std::log(64.);
            double v=f==2?(x.h-x.l)*128./126.:std::log(x.h/x.l)/std::log(1024.);
            axis=w>=v?1:2;
        }
        double m=midpoint(x,f,axis);
        if(m==0. && f!=1){axis=3-axis;m=midpoint(x,f,axis);}
        // A saturated branch never authorizes removal from the cover.
        ensure(m!=0.);
        auto both=children(x,axis,m);
        double floor=nodes[9*i+6];
        Bound left=build(both.first,floor),right=build(both.second,floor);
        ensure(left.lo>=floor&&right.lo>=floor);
        queue.erase(key(i));divisible.erase(key(i));oldest.erase(i);
        nodes[9*i+7]=axis;nodes[9*i+8]=0;
        append(both.first,left,i);
        append(both.second,right,i);
        ++state[4];
    }
    template<class Build,class Seed,class Price>
    void run(int cap,int extra,bool fair,Corners& table,double& best,
             const Build& build,const Seed& seed,const Price& price){
        if(fresh){
            for(Box x:initial)append(x,build(x,-INFINITY),-1);
            seed();
            while(!closed(best) && int(table.size())+(f==1?1:2)<=cap)split(false,false,build);
            price();
            state[k+4]=best;
        }else best=state[k+4];
        // Reprice every improving raw incumbent at the step where it arose,
        // even in a long batch. This makes the result invariant to chunking.
        for(int i=0;i<extra;++i){
            split(fair && int(state[k+5])%4==3,fair,build);
            if(best<state[k+4]){price();state[k+4]=best;}
            ++state[k+5];
        }
        state[0]=lower();
        ensure(state[0]<=state[1] && state[0]<=best && finite_vector(state));
    }
    Point anchor(const Design& x){
        int j=k+6+n;
        if(fresh){
            Point c=endpoint(x,.5,nullptr,time);
            std::copy(c.model.w.begin(),c.model.w.end(),state.begin()+k+6);
            state[j]=c.cost.lo;state[j+1]=c.cost.hi;
            std::copy(c.model.mu.begin(),c.model.mu.end(),state.begin()+j+2);
            std::copy(c.model.V.begin(),c.model.V.end(),state.begin()+j+2+d);
            return c;
        }
        Proposal p(n,d);
        std::copy_n(state.begin()+k+6,n,p.w.begin());
        std::copy_n(state.begin()+j+2,d,p.mu.begin());
        std::copy_n(state.begin()+j+2+d,d*d,p.V.begin());
        return Point(std::move(p),.5,{state[j],state[j+1]});
    }
};
} } }

// family 1 = Student, 2 = linked (y = ac), 3 = beta (y = delta).
// Initial cap counts vertices. Extra counts additional binary splits. The
// returned y for the linked incumbent is c, as in the public model.
// The public verifier replays from empty state. Structural validation alone
// cannot authenticate numeric floors. Errors leave all input vectors intact.
int pn_secondary(double* X,int n,int d,int bits,int family,int cap,int extra,double seconds,
                 std::vector<double>& nodes,std::vector<double>& cache,
                 std::vector<double>& state,bool fair,bool sharpen) noexcept {
    using namespace pn_value;
    using namespace secondary;
    try{
        require(X&&d>=1&&d<=8&&n>d+1&&n<=1000&&bits>=128&&bits<=1024&&
                family>=1&&family<=3&&cap>=(family==1?2:family==2?4:13)&&
                cap<=100000&&extra>=0&&extra<=1000000&&std::isfinite(seconds)&&seconds>0&&
                nodes.size()<=18000054&&cache.size()<=6000039&&state.size()<=2048&&
                FLT_EVAL_METHOD==0&&std::fegetround()==FE_TONEAREST&&
                std::all_of(X,X+n*d,[](double v){return std::isfinite(v);}));
        if(nodes.size()+18ULL*extra>18000054)return 6;
        prec=bits;
        Budget time(seconds);
        Design data(X,n,d);
        Corners table;
        Tree tree(family,bits,data,time,nodes,cache,state,table);
        if(tree.state[4]+extra>1000000 || (tree.fresh&&cap+extra>1000000))return 6;
        if(family==1){
            Point c=tree.anchor(data),best=c;
            if(tree.fresh)table.emplace(std::make_pair(.5,0.),c.cost.lo);
            else require(table.at({.5,0.})==c.cost.lo);
            auto val=[&](double a){
                auto key=std::make_pair(a,0.);
                auto i=table.find(key);
                if(i!=table.end())return i->second;
                Point v=endpoint(data,a,&c,time);
                if(v.cost.hi<best.cost.hi)best=v;
                return table.emplace(key,v.cost.lo).first->second;
            };
            auto build=[&](Box x,double parent)->Bound{
                double l=val(x.a),r=val(x.b);
                return {std::max(parent,slab(n,d,x.a,x.b,l,r)),1};
            };
            auto price=[&](){tree.record(best.cost.hi,best.a,0.,best.model.mu,best.model.V);};
            tree.run(cap,extra,fair,table,best.cost.hi,build,[](){},price);
        }else if(family==2){
            Point c=tree.anchor(data);
            linked::Work work(data,time,&c);
            work.recover36=true;
            linked::Solve search(work);
            search.cache.swap(table);
            auto build=[&](Box x,double parent)->Bound{
                auto y=search.build(x.a,x.b,x.l,x.h,parent);
                return {y.lower,y.a_first?1:2};
            };
            auto price=[&](){
                DV mu(d),om(d*d);double cc;
                double u=linked::export_price(work,search.best,mu.data(),om.data(),&cc);
                tree.record(u,search.best.a,cc,mu,om);
            };
            tree.run(cap,extra,fair,search.cache,search.best.hi,build,[](){},price);
            search.cache.swap(table);
        }else{
            DV y(n*d);
            for(int i=0;i<n;++i)for(int j=0;j<d;++j)y[i*d+j]=X[i+n*j];
            double* w=tree.state.data()+tree.k+6;
            if(tree.fresh){
                Proposal trial=data.propose(.5,true,time);
                std::copy(trial.w.begin(),trial.w.end(),w);
            }
            bv::Solver solver(y.data(),n,d,bits,w);
            betatree::Search search(solver,time);
            search.sharpen=sharpen;
            search.table.swap(table);
            auto build=[&](Box x,double parent)->Bound{
                auto z=search.build(x.a,x.b,x.l,x.h,parent);
                return {z.lower,z.in_a?1:2};
            };
            auto price=[&](){
                DV mu(d),om(d*d);double tmp[15]={};
                tmp[0]=tree.lower();tmp[3]=search.aa;tmp[4]=search.delta;
                int rc=pn_beta_price(X,n,d,bits,tmp,search.weights.data(),mu.data(),om.data());
                ensure(rc==0||rc==1);
                tree.record(tmp[1],tmp[3],tmp[4],mu,om);
            };
            tree.run(cap,extra,fair,search.table,search.best,build,[&](){search.vertex(1,8);},price);
            search.table.swap(table);
        }
        DV next;
        next.reserve(3*table.size());
        for(const auto& p:table)next.insert(next.end(),{p.first.first,p.first.second,p.second});
        time.poll();
        nodes.swap(tree.nodes);state.swap(tree.state);cache.swap(next);
        return 0;
    }catch(const Timeout&){return 2;}
     catch(const secondary::Invalid&){return 3;}
     catch(const Numerical&){return 4;}
     catch(int){return 4;}
     catch(const std::bad_alloc&){return 6;}
     catch(...){return 5;}
}
#endif
