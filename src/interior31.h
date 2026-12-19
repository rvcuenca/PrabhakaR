    struct Choice31 { Span target{}; double margin=0; };
    static double quadratic31(double u,double v,double charge){
        ensure(std::isfinite(charge)&&charge>=0);
        const double edge=std::min(u,v);
        if(charge==0)return edge;
        Ball c=charge,diff=Ball(std::max(u,v))-edge;
        Ball excess=large(0,4*c-diff);
        return (Ball(edge)-excess*excess/(16*c)).down();
    }
    static double rectangle31(const double *lo, Axis31 costs, double t0,double t1,
                              double &ca,double &cr,int &focus){
        int who[2]; double fee[2];
        auto side31=[&](int j,double c,double tr){
            int i=2*j;
            double q=quadratic31(lo[i],lo[i+1],c);
            double z=(Ball(lo[i+1])-tr).down();
            if(z>q){
                who[j]=i+1;fee[j]=std::max(0.,lo[i+1]-z);return z;
            }
            who[j]=lo[i+1]<lo[i]?i+1:i;
            fee[j]=std::max(0.,lo[who[j]]-q);
            return q;
        };
        double u=side31(0,costs.hr0,t0),v=side31(1,costs.hr1,t1);
        double q=quadratic31(u,v,costs.ha);
        int j=v<u;
        ca=std::max(0.,std::min(u,v)-q);cr=fee[j];focus=who[j];
        return q;
    }
    // Costs depend on the six endpoints alone within a fixed session.
    // No corner price or cutoff enters this lookup.
    using Band31=std::tuple<double,double,double,double,double,double>;
    std::map<Band31,Axis31> fees31;
    Axis31 fee31(const Cell &c,double x,double end){
        Band31 key(c.a,c.b,c.r,c.s,x,end);
        auto e=fees31.find(key);
        if(e!=fees31.end())return e->second;
        auto f=axis31(c.a,c.b,c.r,c.s,x,end,n,d);
        auto tighter=[&](double a,double base){
            double cost=std::min({base,ratio31(a,c.r,c.s,x,end,n,d),
                                  high31(a,c.r,c.s,x,end,n,d)});
            if(sharp36)cost=std::min(cost,inverse36(a,c.r,c.s,x,end,n,d));
            return cost;
        };
        f.hr0=tighter(c.a,f.hr0);
        f.hr1=tighter(c.b,f.hr1);
        if(fees31.size()<200000)fees31.emplace(key,f);
        return f;
    }
    // Sweep the common refinement of four possibly different alpha grids.
    // Every elementary interval retains its enclosing knot-pair bounds.
    void combine31(Cell &c,Choice31 *choice){
        double l=std::max(c.left,(Ball(.03125)/c.s).down());
        double h=std::min(c.right,(Ball(32)/c.r).up());
        double t[2],logcost[2]={INFINITY,INFINITY};
        for(int j=0;j<2;++j){
            t[j]=(c.pt[2*j]->tail-c.pt[2*j+1]->tail).up();
            if(c.s<=1){
                // The log-coordinate minimum with equal endpoint values
                // is exactly minus its total charge (rounded down).
                logcost[j]=-log_chord(j?c.b:c.a,c.r,c.s,0.,0.);
            }
        }
        if(l>h){
            // The physical intersection is empty. A finite vacuous floor
            // preserves the tree convention used by the native verifier.
            c.lower=std::max(c.lower,goal);
            return;
        }
        size_t pos[4]={};double worst=INFINITY;
        const double limits[]={.25,.375,.5,.625,.75,.875,.9375,.96875};
        double x=l;
        for(double stop:limits){
            if(stop<x || (stop==x && h>x))continue;
            double end=std::min(h,stop);
            auto fees=fee31(c,x,end);
            fees.hr0=std::min(fees.hr0,logcost[0]);
            fees.hr1=std::min(fees.hr1,logcost[1]);
            do{
                double z=end,floors[4];
                for(int i=0;i<4;++i){
                    auto &vv=c.pt[i]->spans;
                    size_t &j=pos[i];
                    while(j+1<vv.size()&&vv[j].y<=x)++j;
                    ensure(j<vv.size()&&vv[j].x<=x&&x<=vv[j].y);
                    z=std::min(z,vv[j].y);
                    floors[i]=std::max(c.l[i],vv[j].lo);
                }
                int focus;double ca,cr;
                double y=rectangle31(floors,fees,t[0],t[1],ca,cr,focus);
                if(y<worst){
                    worst=y;
                    c.ca=ca;c.cr=cr;c.focus=focus;
                    if(choice){
                        // For scheduling only. When a right-sided transfer
                        // hides a weak left column, first consider repairing
                        // that column if a chord would be cheaper.
                        double fee=focus<2?fees.hr0:fees.hr1;
                        if(focus%2 && floors[focus-1]<floors[focus] &&
                           floors[focus]>=goal && fee<cr){
                            --focus;c.focus=focus;
                        }
                        choice->margin=fees.ha+std::min(fee,t[focus/2]);
                        choice->target=c.pt[focus]->spans[pos[focus]];
                        choice->target.lo=floors[focus];
                    }
                }
                ensure(z>x||x==h);
                x=z;
            }while(x<end);
            if(x==h)break;
        }
        ensure(x==h && std::isfinite(worst));
        c.lower=std::max(c.lower,worst);
    }
