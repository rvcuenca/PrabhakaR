// Included inside pn_value::ordinary. The tree stores every event.
// Active cells and their ages are derived, never trusted as input.
struct Session : Search {
    using Search::Search;
    DV history;
    std::map<int,Cell> live;
    int turns=0;
    static int count(double z,int limit){
        ensure(0<=z && z<=limit && z==std::floor(z));
        return int(z);
    }
    static bool same(const double *a,const double *b){
        for(int j:{2,4,14})if(a[j]!=b[j]||a[j+1]!=b[j+1])return false;
        return true;
    }
    static bool partition(const double *p,const double *l,const double *r){
        int split=0;
        for(int j:{2,4,14}){
            if(l[j]!=p[j]||r[j+1]!=p[j+1])return false;
            if(l[j+1]==p[j+1] && r[j]==p[j])continue;
            if(l[j+1]!=r[j])return false;
            ++split;
        }
        return split==1;
    }
    void activate(Cell c){
        ensure(live.emplace(c.age,c).second);
        heap.push(c);
    }
    void add(Cell c,int parent,int age=-1){
        c.age=age<0?c.id:age;
        history.insert(history.end(),{double(c.id),double(parent),c.a,c.b,c.r,c.s,c.lower,
            c.l[0],c.l[1],c.l[2],c.l[3],double(c.focus),c.ca,c.cr,c.left,c.right});
        activate(c);
    }
    void load(const DV &nodes,const DV &columns,const DV &knots,const DV &meta){
        if(nodes.empty()){
            ensure(columns.empty()&&knots.empty()&&meta.empty());
            add(build(.5,32,.03125,256,-1,-INFINITY),-1);
            return;
        }
        ensure(nodes.size()%16==0 && nodes.size()/16<=10000000 &&
               columns.size()%9==0 && knots.size()%9==0 && meta.size()==6);
        for(const DV *v:{&nodes,&columns,&knots,&meta})
            ensure(std::all_of(v->begin(),v->end(),[](double x){return std::isfinite(x);}));
        serial=int(nodes.size()/16);
        ensure(columns.size()/9<=4u*serial && knots.size()/9<=40u*serial);
        for(size_t j=0;j<columns.size();j+=9){
            const double *b=&columns[j];
            ensure(b[0]>=.5&&b[0]<=32&&b[1]>=.03125&&b[1]<=256);
            ensure(.125<=b[6]&&b[6]<b[7]&&b[7]<=.96875);
            auto key=std::make_pair(b[0],b[1]);
            ensure(cache.empty()||cache.rbegin()->first<key);
            auto it=cache.emplace_hint(cache.end(),key,Column{});
            Column &v=it->second;
            v.n=n;v.d=d;v.a=b[0];v.r=b[1];v.student=b[2];v.link=b[3];v.base=b[4];
            v.lo=b[5];v.x=b[6];v.y=b[7];v.charge=b[8];
            ensure(st.emplace(v.a,v.student).first->second==v.student);
        }
        // The two verified lexicographic orders allow a linear merge.
        auto current=cache.begin();
        for(size_t j=0;j<knots.size();j+=9){
            if((j&8191)==0)timer.poll();
            const double *b=&knots[j];
            if(j)ensure(std::tie(b[-9],b[-8],b[-7])<std::tie(b[0],b[1],b[2]));
            auto key=std::make_pair(b[0],b[1]);
            while(current!=cache.end()&&current->first<key)++current;
            ensure(current!=cache.end()&&current->first==key);
            Column &v=current->second;
            ensure(.125<=b[2]&&b[2]<=.96875);
            bool tried=count(b[4],1)==1;
            int code=count(b[5]+1,1000000)-1;
            ensure(tried==(code>=0) && b[5]==code);
            int it=count(b[8],10000);
            if(code==0){
                ensure(it>0 && b[3]>=b[6] && b[3]<=b[7]);
                steps+=it;
            }else ensure(b[6]==0&&b[7]==0&&it==0);
            direct+=tried;refused+=(code>0);
            v.points.emplace_hint(v.points.end(),b[2],Knot{Ball(),b[3],tried,code,b[6],b[7],b[8]});
        }
        for(auto &u:cache){
            auto &v=u.second;
            for(double a:{.125,.375,.625,.8125,.9375,.96875,v.x,v.y})ensure(v.points.count(a));
            ensure(v.points.upper_bound(v.x)->first==v.y);
        }
        ensure(nodes[2]==.5&&nodes[3]==32&&nodes[4]==.03125&&nodes[5]==256&&
               nodes[14]==.125&&nodes[15]==.96875&&nodes[1]==-1);
        std::vector<int> child(serial,-1),degree(serial),ages(serial);
        for(int i=0;i<serial;++i){
            const double *b=&nodes[16*i];
            ensure(b[0]==i&&b[2]<b[3]&&b[4]<b[5]&&b[14]<b[15]&&b[12]>=0&&b[13]>=0);
            count(b[11],3);
            for(double x:{b[2],b[3]})for(double y:{b[4],b[5]}){
                auto &q=cache.at({x,y}).points;
                ensure(q.count(b[14])&&q.count(b[15]));
            }
            if(!i)continue;
            int parent=count(b[1],i-1);
            ensure(b[6]>=nodes[16*parent+6]);
            if(++degree[parent]==1)child[parent]=i;
            else ensure(degree[parent]==2&&child[parent]+1==i);
        }
        for(int i=0;i<serial;++i){
            if((i&1023)==0)timer.poll();
            const double *b=&nodes[16*i];
            if(degree[i]){
                ++turns;
                int j=child[i];const double *l=&nodes[16*j];
                if(degree[i]==1){
                    ensure(same(b,l));ages[j]=ages[i];
                }else {
                    ensure(partition(b,l,l+16));ages[j]=j;ages[j+1]=j+1;
                }
                continue;
            }
            Cell c{};c.id=i;c.age=ages[i];c.a=b[2];c.b=b[3];c.r=b[4];c.s=b[5];
            c.lower=b[6];c.focus=int(b[11]);c.ca=b[12];c.cr=b[13];c.left=b[14];c.right=b[15];
            int j=0;
            for(double x:{c.a,c.b})for(double y:{c.r,c.s}){
                c.pt[j]=&cache.at({x,y});c.l[j]=b[7+j];++j;
            }
            activate(c);
        }
        reuse=4*serial-int(cache.size());
        W.vertices=count(meta[4],int(cache.size()));
        ensure(meta[0]==direct && meta[1]==reuse && meta[2]==refused &&
               meta[3]==steps && meta[5]==turns && direct<=turns && !live.empty());
        history=nodes;
    }
    Cell first(){
        // A forced split may leave a stale queue entry. Only the unique
        // current id at its age is live. This order survives serialization.
        while(!heap.empty()){
            Cell c=heap.top();
            auto p=live.find(c.age);
            if(p!=live.end()&&p->second.id==c.id)return c;
            heap.pop();
        }
        throw Numerical{};
    }
    // Reuse a previously priced, more dispersed shape at competitive
    // inherited columns. The donor must dominate separately in a,r,alpha.
    Ball origin38(double a,double r,double t){
        Ball k=Ball(a)+p,x=(Ball(a)+r)*t,y=(k+r)*t;
        return p*(logr(k)+gamlog(y)-gamlog(y+t))
            +gamlog(a)-gamlog(k)+gamlog(y)-gamlog(x);
    }
    bool lift38(Column& v,double t){
        if(cache.size()>4096)return false;
        int count=0;
        for(const auto& kv:cache){
            const auto& donor=kv.second;
            if(donor.a>v.a)break;
            if(donor.r<v.r || donor.r>v.r*2. || &donor==&v)continue;
            auto it=donor.points.upper_bound(t);
            while(it!=donor.points.begin()){
                --it;
                if(it->first<.75*t)break;
                const Knot &key=it->second;
                if(key.code!=0 || key.vertex_low<=goal+.05)continue;
                if(++count>24)return false;
                Ball constant=Ball(key.vertex_low)-n*origin38(donor.a,donor.r,it->first);
                double floor=(constant+n*origin38(v.a,v.r,t)).down();
                if(floor<=goal+.05)continue;
                // One unary transaction for the whole affected column.
                for(auto j=v.points.lower_bound(it->first);j!=v.points.end();++j){
                    double y=(constant+n*origin38(v.a,v.r,j->first)).down();
                    Knot& h=j->second;
                    if(h.code==0)ensure(y<=h.vertex_high);
                    h.lower=std::max(h.lower,y);
                }
                if(!v.weights.empty())v.update();
                return true;
            }
        }
        return false;
    }
    // Reprice a weak, competitive inherited knot instead of indefinitely
    // bisecting cells that share it. Keep both successful enclosures by
    // intersection. A strict improvement consumes one unary tree event.
    // Unsuccessful requests leave the prior proof unchanged.
    bool refresh36(const Cell &c){
        for(auto ptr:c.pt){
            Column &v=*ptr;
            for(auto &entry:v.points){
                Knot &k=entry.second;
                bool retry=k.code==20 || k.code==86 || (sharp38 && k.code>0);
                if(k.checked36 || (!retry&&(k.code!=0 || (!sharp38 && k.iterations>=640) ||
                   k.vertex_high-k.vertex_low<=1.e-5)) || k.lower>goal+.05 ||
                   entry.first<c.left || entry.first>c.right)continue;
                if(sharp38 && k.iterations>=640 && lift38(v,entry.first))return true;
                k.checked36=true;
                timer.poll();
                double u[5]={};
                int rc=(sharp38 ? pn_vx_solve38 : pn_vx_solve36)(native.h,v.a,v.r,entry.first,640,1.e-8,u);
                if(rc==0){
                    ensure(std::isfinite(u[0]) && std::isfinite(u[1]) &&
                           u[0]<=u[1] && u[2]>=1 && u[2]<=(sharp38?10000:640) && u[2]==std::floor(u[2]));
                    if(retry){
                        ensure(refused>0);
                        --refused;
                        k.code=0;
                        k.vertex_low=u[0];
                        k.vertex_high=u[1];
                    }else{
                        if(u[0]<=k.vertex_low && u[1]>=k.vertex_high)continue;
                        k.vertex_low=std::max(k.vertex_low,u[0]);
                        k.vertex_high=std::min(k.vertex_high,u[1]);
                    }
                    k.lower=std::max(k.lower,u[0]);
                    ensure(k.lower<=k.vertex_high);
                    // meta counts the contractions represented by the current
                    // successful knot records, as checked by Session::load.
                    steps+=int(u[2])-int(k.iterations);
                    k.iterations=u[2];
                    if(!v.weights.empty())v.update();
                    return true;
                }
            }
        }
        return false;
    }
    bool divide(const Cell &c,bool fair){
        double x[3]={c.a,c.r,c.left},y[3]={c.b,c.s,c.right};
        int j=0;
        if(fair){
            // Longest interval in log coordinates, ties resolved in a,r,alpha order.
            for(int k=1;k<3;k++)if(y[k]/x[k]>y[j]/x[j])j=k;
        }else {
            double ax=std::max(c.ca,c.cr);
            j=(ax<.00001 ? c.b/c.a>=c.s/c.r : c.ca>c.cr)?0:1;
        }
        double m=std::sqrt(x[j]*y[j]);
        if(!(m>x[j]&&m<y[j]))m=(x[j]+y[j])*.5;
        if(sharp36 && !(m>x[j]&&m<y[j]))return false;
        ensure(m>x[j]&&m<y[j]);
        double old=y[j];y[j]=m;
        add(build(x[0],y[0],x[1],y[1],c.id,c.lower,x[2],y[2]),c.id);
        x[j]=m;y[j]=old;
        add(build(x[0],y[0],x[1],y[1],c.id,c.lower,x[2],y[2]),c.id);
        return true;
    }
    void advance(int cap,bool fair,bool legacy,bool force,bool ties){
        auto needed=[&](const Cell &c){
            return force || (ties ? c.lower<=goal : c.lower<goal);
        };
        int stop=turns+cap;
        // Within a batch the cutoff is fixed. A skipped leaf can never
        // become eligible, since all replacements inherit its floor. Fair
        // service always divides the selected cell, assigning new ages.
        int oldest=0;
        if(accelerated && !legacy)
            history.reserve(history.size()+16ULL*cap);
        while(legacy ? (direct<cap && serial<10*cap) : turns<stop){
            timer.poll();
            Cell c=first();
            if(!needed(c))break;
            // Every fourth event services the oldest eligible box. A
            // unary refresh inherits age so it cannot defeat the queue.
            bool due=fair && turns%4==0;
            if(due){
                auto it=live.lower_bound(oldest);
                while(it!=live.end()&&!needed(it->second))++it;
                ensure(it!=live.end());
                c=it->second;oldest=c.age+1;
            }
            ensure(live.erase(c.age)==1);
            if(!due && interior){
                Choice31 pick;
                bool refreshed=sharp36 && refresh36(c);
                Cell next=build(c.a,c.b,c.r,c.s,c.id,c.lower,c.left,c.right,&pick);
                if(refreshed || next.lower>c.lower){
                    add(next,c.id,c.age);++turns;continue;
                }
                // The diagnostic build reused four existing columns. No
                // node was emitted, so undo only its provisional counters.
                --serial;reuse-=4;
                Span v=pick.target;
                if(!(v.x<v.y)){
                    // No physical interval. Forced service still preserves
                    // the complete closed spatial cover.
                    next.id=c.id;
                    if(!divide(next,fair)){activate(c);break;}
                    ++turns;continue;
                }
                Column &col=*next.pt[next.focus];
                const Knot &p0=col.points.at(v.x),&p1=col.points.at(v.y);
                // Do not keep aiming above the lower knot price. If a
                // higher target is attainable, try to pay for both chords.
                double room=std::min(p0.lower,p1.lower)-v.lo;
                double margin=std::min(pick.margin,1.);
                if(p0.tried && p1.tried)margin=std::min(margin,.8*std::max(0.,room));
                double deficit=goal+margin-v.lo;
                if(deficit>0 && (v.y-v.x>1.e-11 || (sharp38 && (!p0.tried||!p1.tried))) &&
                   refine(*next.pt[next.focus],v.x,v.y)){
                    add(build(c.a,c.b,c.r,c.s,c.id,c.lower,c.left,c.right),c.id,c.age);
                }else{
                    next.id=c.id;
                    if(!divide(next,fair)){activate(c);break;}
                }
                ++turns;continue;
            }
            if(!due){
                bool stale=false;
                Span focus{};
                for(int i=0;i<4;i++){
                    auto &w=*c.pt[i];
                    thaw(w);
                    Span v=w.range(c.left,c.right);
                    stale|=v.lo>c.l[i];
                    if(i==c.focus)focus=v;
                }
                // Once the weakest column already clears the goal, a
                // residual shortfall is a shape interpolation issue. A
                // fixed one-unit margin can force indefinite refinement
                // of a column whose exact minimum is inside that margin.
                double err=std::max(0.,(accelerated?goal+std::min(1.,std::max(0.,goal-c.lower)):goal+1.)-focus.lo);
                if(stale||(err>std::max(c.ca,c.cr)*.7 &&
                    refine(*c.pt[c.focus],focus.x,focus.y))){
                    add(build(c.a,c.b,c.r,c.s,c.id,c.lower,c.left,c.right),c.id,c.age);
                    ++turns;continue;
                }
            }
            if(!divide(c,fair)){activate(c);break;}
            ++turns;
        }
    }
    void save(DV &nodes,DV &columns,DV &knots,DV &meta,double* out){
        Cell c=first();
        // Reporting a limit may need first access to a legacy column.
        // Never mutate that cache merely because a batch ended here.
        Column &src=*c.pt[c.focus];
        Span focus{};
        if(accelerated && src.weights.empty()){
            Column tmp=src;
            thaw(tmp);
            focus=tmp.range(c.left,c.right);
        }else{
            thaw(src);
            focus=src.range(c.left,c.right);
        }
        DV col,knot,counts={double(direct),double(reuse),double(refused),
                            double(steps),double(W.vertices),double(turns)};
        size_t nk=0;
        for(const auto &u:cache)nk+=u.second.points.size();
        col.reserve(9*cache.size());knot.reserve(9*nk);
        for(const auto &u:cache){
            const auto &v=u.second;
            col.insert(col.end(),{v.a,v.r,v.student,v.link,v.base,v.lo,v.x,v.y,v.charge});
            for(const auto &k:v.points){
                const auto &b=k.second;
                knot.insert(knot.end(),{v.a,v.r,k.first,b.lower,double(b.tried),
                    double(b.code),b.vertex_low,b.vertex_high,b.iterations});
            }
        }
        timer.poll();
        out[0]=c.lower;out[1]=direct;out[2]=reuse;out[3]=refused;
        out[4]=steps;out[5]=cache.size();out[6]=live.size();
        out[7]=c.a;out[8]=c.b;out[9]=c.r;out[10]=c.s;out[11]=serial;
        out[12]=focus.x;out[13]=focus.y;out[14]=W.vertices;
        nodes.swap(history);columns.swap(col);knots.swap(knot);meta.swap(counts);
    }
};
