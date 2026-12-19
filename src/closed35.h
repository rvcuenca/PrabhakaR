// Raw precision. Enclose the radial loss, its derivatives, and the
// posterior precision on the full shape/radius box. See closed35.md.
#ifndef PRABHAKAR_CLOSED35_H
#define PRABHAKAR_CLOSED35_H
namespace j35 {
struct Closed {
    struct Corner {
        B a,v,k,b,c,ratio,score,curv;
        Corner(const B& aa,const B& vv,const B& p) :
            a(aa),v(vv),k(a+p),b(a*(B(1)-v)),c(k*v) {
            if(!arb_gt(a,B(.375)) || !arb_is_nonnegative(v) || !arb_lt(v,B(1)))
                throw Miss();
            ratio=lgb(a)-lgb(k);
            score=bv34::psi(a)-bv34::psi(k);
            curv=bb34::tri(a+B(1))-bb34::tri(k+B(1));
        }
        B W(const B& t)const {
            if(arb_is_zero(v))return k/t;
            return (k+c/(b*t+c))/t;
        }
    };
    const int f;
    const B a,v,p;
    const Corner l,r;
    Closed(int family,const B& aa,const B& vv,int d) :
        f(family),a(aa),v(f==1 ? B(0) : vv),p(.5*d),
        l(bv34::low(a),bv34::low(v),p),r(bv34::high(a),bv34::high(v),p) {
        if((f!=1 && f!=2) || d<1 || d>8)throw Miss();
    }
    // u is a squared radius. Clip excess width from ball arithmetic.
    static B left(const B& u){return bv34::large(B(0),bv34::low(u));}
    B weight(const B& u)const {
        B hi=bv34::high(u);
        if(arb_is_negative(hi))throw Miss();
        B w=hull(l.W(B(1)+hi),r.W(B(1)+left(u)));
        fin(w);return w;
    }
    void row(const B& u,B& value,B* g,B H[][4])const {
        const B one(1),two(2),ul=left(u),uh=bv34::high(u);
        if(arb_is_negative(uh))throw Miss();
        const B tl=one+ul,th=one+uh,ltl=logb(tl),lth=logb(th);
        const B t=hull(tl,th);
        value=hull(r.ratio+l.k*ltl,l.ratio+r.k*lth);
        if(f==1){
            g[0]=hull(l.score+ltl,r.score+lth);
            g[1]=hull(l.k/th,r.k/tl);
            H[0][0]=hull(l.curv+one/sq33(l.a)-one/sq33(l.k),
                         r.curv+one/sq33(r.a)-one/sq33(r.k));
            H[0][1]=H[1][0]=hull(one/th,one/tl);
            H[1][1]=hull(-l.k/sq33(th),-r.k/sq33(tl));
            return;
        }
        // A = a(1-v)t + vk. Both M=A/(at) and A are affine in v.
        auto m=[](const Corner& x,const B& w,const B& y){
            return (B(1)-w)+x.k*w/(x.a*y);
        };
        B ml=bv34::small(m(r,l.v,th),m(r,r.v,th));
        B mh=bv34::large(m(l,l.v,tl),m(l,r.v,tl));
        value=value-hull(logb(ml),logb(mh));
        auto A=[](const Corner& x,const B& w,const B& y){
            return x.a*(B(1)-w)*y+x.k*w;
        };
        B al=l.b*tl+l.c,ah=r.b*th+r.c;
        B amin=bv34::small(al,A(l,r.v,tl)),amax=bv34::large(ah,A(r,l.v,th));
        B inv=hull(one/sq33(amax),one/sq33(amin));
        g[0]=hull(l.score+ltl+p*l.v/(l.a*al),r.score+lth+p*r.v/(r.a*ah));
        g[1]=hull((l.a*ul-p)/al,(r.a*uh-p)/ah);
        B ql=l.c/(l.b*th+l.c),qh=r.c/(r.b*tl+r.c);
        g[2]=hull((l.k+ql)/th,(r.k+qh)/tl);
        auto aa=[&](const Corner& x,const B& y){
            B z=p*(one-x.v)*y/(x.k*(x.b*y+x.c));
            return x.curv+z*(two/x.k+z);
        };
        H[0][0]=hull(aa(r,tl),aa(l,th));
        H[1][1]=sq33(g[1]);
        H[2][2]=hull(-(l.k+ql*(two-ql))/sq33(th),
                     -(r.k+qh*(two-qh))/sq33(tl));
        H[0][1]=H[1][0]=p*t*inv;
        H[0][2]=H[2][0]=hull(one/th,one/tl)-p*v*(one-v)*inv;
        H[1][2]=H[2][1]=a*(a+p)*inv;
    }
};
}
#endif
