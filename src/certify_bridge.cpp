#include <Rcpp.h>
#include <cmath>
extern "C" void pn_student_cert(double*,int*,int*,int*,int*,int*,double*,double*,double*,double*,double*,int*) noexcept;
extern "C" void pn_fixed_cert(double*,int*,int*,int*,double*,int*,int*,double*,double*,double*,double*,double*,double*,int*) noexcept;

extern "C" void pn_beta_box(double*,int,int,int,int,double,double*,double*,double*,int*) noexcept;
extern "C" void pn_moving_box(double*,int,int,int,double*,int,int,double,double*,double*,double*,double*,double*,double*,int*) noexcept;
extern "C" void pn_linked_cert(double*,int*,int*,int*,int*,double*,double*,double*,double*,int*) noexcept;
extern "C" void pn_prototype_cover(double*,int,int,int,double,double,double*,double*,int*) noexcept;
extern "C" void pn_universal_weights(double*,int,int,int,double,double*,double*,int*) noexcept;

extern "C" int pn_refine(double*,int,int,int,int,double,double,double,double,double,const double*,double*) noexcept;
#include <chrono>
// [[Rcpp::export]]
SEXP native_certify_value(SEXP data, SEXP mode, SEXP shape, SEXP bits, SEXP maxsteps, SEXP seconds) {
    auto integer = [](SEXP a, int lower, int upper) {
        if (TYPEOF(a)!=INTSXP || XLENGTH(a)!=1 || INTEGER(a)[0]<lower || INTEGER(a)[0]>upper)
            Rcpp::stop("Invalid integer control.");
        return INTEGER(a)[0];
    };
    int m=integer(mode,0,10), b=integer(bits,100,1024), limit=integer(maxsteps,3,100000);
    if (TYPEOF(data)!=REALSXP || !Rf_isMatrix(data) ||
        TYPEOF(shape)!=REALSXP || XLENGTH(shape)!=(m>=5 && m<=7 ? 6:(m==9?4:3)) ||
        TYPEOF(seconds)!=REALSXP || XLENGTH(seconds)!=1) Rcpp::stop("Invalid certificate buffers.");
    int n=Rf_nrows(data), d=Rf_ncols(data), status=5;
    double time=REAL(seconds)[0];
    if (n<1 || n>100000 || d<1 || d>64 || n*(d+1)>200000 || XLENGTH(data)!=n*d ||
        !std::isfinite(time) || time<=0) Rcpp::stop("Invalid dimensions or deadline.");
    Rcpp::NumericVector out(7), mu(d), wl(n), wh(n), mesh(limit);
    Rcpp::NumericMatrix omega(d,d);
    if (m>=5) {
        Rcpp::NumericVector result(15), fit(3), cover(96*10);
        if (m==10) {
            pn_beta_box(REAL(data),n,d,b,limit,time,result.begin(),mu.begin(),omega.begin(),&status);
            fit[0]=result[3];fit[1]=result[4];
        } else if (m==9) {
            auto start=std::chrono::steady_clock::now();
            pn_prototype_cover(REAL(data),n,d,b,time,REAL(shape)[0],result.begin(),cover.begin(),&status);
            if (!status) pn_universal_weights(REAL(data),n,d,b,time-result[4],wl.begin(),wh.begin(),&status);
            if (!status && n<=1000 && n>d+1 && std::isfinite(REAL(shape)[1]) &&
                std::isfinite(REAL(shape)[2])) {
                int cap=std::min(limit,50000);
                double remaining=time-std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
                if (remaining<=0) status=2;
                else {
                    Rcpp::NumericVector ord(15);
                    int z=pn_refine(REAL(data),n,d,b,cap,remaining,REAL(shape)[1],
                                    REAL(shape)[2],REAL(shape)[0],REAL(shape)[3],cover.begin(),ord.begin());
                    if(z==0) return Rcpp::List::create(Rcpp::_["code"]=status,Rcpp::_["out"]=result,
                         Rcpp::_["wl"]=wl,Rcpp::_["wh"]=wh,Rcpp::_["cover"]=cover,Rcpp::_["ordinary"]=ord);
                    if(z==2)status=2;
                    // No new lower bound for a numerical refusal.
                }
            }
        } else if (m==8) {
            pn_linked_cert(REAL(data),&n,&d,&b,&limit,&time,result.begin(),mu.begin(),omega.begin(),&status);
            fit[0]=result[3];fit[1]=result[4];
        } else {
            pn_moving_box(REAL(data),n,d,m-4,REAL(shape),b,limit,time,result.begin(),mu.begin(),
                          omega.begin(),wl.begin(),wh.begin(),fit.begin(),&status);
        }
        return Rcpp::List::create(Rcpp::_["code"]=status,Rcpp::_["out"]=result,Rcpp::_["mu"]=mu,
            Rcpp::_["Omega"]=omega,Rcpp::_["wl"]=wl,Rcpp::_["wh"]=wh,Rcpp::_["shape"]=fit,Rcpp::_["cover"]=cover);
    }
    if (m<2) {
        pn_student_cert(REAL(data),&n,&d,&m,&b,&limit,&time,out.begin(),mu.begin(),omega.begin(),
                        mesh.begin(),&status);
    } else {
        int f=m-1;
        pn_fixed_cert(REAL(data),&n,&d,&f,REAL(shape),&b,&limit,&time,out.begin(),mu.begin(),
                      omega.begin(),wl.begin(),wh.begin(),&status);
    }
    return Rcpp::List::create(Rcpp::_["code"]=status,Rcpp::_["out"]=out,Rcpp::_["mu"]=mu,
         Rcpp::_["Omega"]=omega,Rcpp::_["wl"]=wl,Rcpp::_["wh"]=wh,Rcpp::_["mesh"]=mesh);
}

// Row-major files contain only numeric values. C++ owns a private copy during
// a batch, so a refusal or timeout cannot partially modify a checkpoint.
using TreeVec=std::vector<double>;
int pn_secondary(double*,int,int,int,int,int,int,double,TreeVec&,TreeVec&,TreeVec&,bool,bool) noexcept;
int pn_ordinary_resume(double*,int,int,int,int,double,double,double,double,double,
                       const double*,double*,TreeVec&,TreeVec&,TreeVec&,TreeVec&,bool,bool,int) noexcept;
namespace {
TreeVec pn_rows(SEXP data,int width) {
    if (Rf_isNull(data)) return {};
    if (TYPEOF(data)!=REALSXP || XLENGTH(data)>100000000)
        Rcpp::stop("Invalid checkpoint buffer.");
    if (!width) return TreeVec(REAL(data),REAL(data)+XLENGTH(data));
    if (!Rf_isMatrix(data) || Rf_ncols(data)!=(width==16 ? 17 : width) ||
        XLENGTH(data)!=static_cast<R_xlen_t>(Rf_nrows(data))*Rf_ncols(data))
        Rcpp::stop("Invalid checkpoint matrix.");
    R_xlen_t n=Rf_nrows(data);
    TreeVec x(n*width);
    for (int j=0;j<width;++j)
        for (R_xlen_t i=0;i<n;++i) x[i*width+j]=REAL(data)[j*n+i];
    return x;
}
Rcpp::NumericMatrix pn_matrix(const TreeVec& v,int width) {
    if(v.size()%width || v.size()>100000000)Rcpp::stop("Invalid output size.");
    int n=int(v.size()/width);
    Rcpp::NumericMatrix a(n,width);
    for(int j=0;j<width;++j)
        for(int i=0;i<n;++i)a(i,j)=v[i*width+j];
    return a;
}
}
// [[Rcpp::export(rng=false)]]
SEXP native_joint_tree(SEXP data, SEXP controls, SEXP args, SEXP prior, SEXP slabs) {
    using namespace Rcpp;
    if (TYPEOF(data)!=REALSXP || !Rf_isMatrix(data) || TYPEOF(controls)!=INTSXP ||
        (XLENGTH(controls)!=6 && XLENGTH(controls)!=7) || TYPEOF(args)!=REALSXP || XLENGTH(args)!=5 ||
        TYPEOF(prior)!=VECSXP || TYPEOF(slabs)!=REALSXP)
        stop("Invalid tree arguments.");
    const int* c=INTEGER(controls);
    const double* p=REAL(args);
    int n=Rf_nrows(data), d=Rf_ncols(data), bits=c[0], family=c[1], cap=c[2], extra=c[3];
    if(d<1 || d>8 || n<=d+1 || n>1000 || XLENGTH(data)!=n*d || bits<128 || bits>1024 ||
       family<1 || family>4 || cap<13 || cap>100000 || extra<0 || extra>100000 ||
       (c[4]!=0 && c[4]!=1) || (c[5]!=0 && c[5]!=1) || p[0]<=0 ||
       !std::all_of(p,p+5,[](double v){return std::isfinite(v);}) ||
       !std::all_of(REAL(data),REAL(data)+n*d,[](double v){return std::isfinite(v);}))
        stop("Invalid tree dimensions or controls.");
    bool fresh=XLENGTH(prior)==0;
    bool accel=XLENGTH(controls)==7;
    bool sharpen=accel && c[6]==3 && family==3;
    if(accel && (fresh || c[5]!=0 ||
       (!sharpen && ((c[6]!=1 && c[6]!=2 && c[6]!=3 && c[6]!=4) || family!=4 || p[4]<=0))))
        stop("Invalid acceleration controls.");
    if(!fresh && XLENGTH(prior)!=(family==4?4:3))stop("Invalid tree state.");
    auto read=[&](int j,int w){return fresh ? TreeVec{} : pn_rows(VECTOR_ELT(prior,j),w);};
    TreeVec nodes=read(0,family==4?16:9);
    if(!fresh && nodes.empty()) stop("Empty partition.");
    if (family<4) {
        TreeVec cache=read(1,3), state=read(2,0);
        int rc=pn_secondary(REAL(data),n,d,bits,family,cap,extra,p[0],nodes,cache,state,c[4],sharpen);
        if(rc) return List::create(_["code"]=rc);
        return List::create(_["code"]=0,_["nodes"]=pn_matrix(nodes,9),
                            _["cache"]=pn_matrix(cache,3),_["state"]=wrap(state));
    }
    if(XLENGTH(slabs)!=960 || !std::all_of(REAL(slabs),REAL(slabs)+960,
                    [](double v){return std::isfinite(v);})) stop("Invalid slab table.");
    TreeVec columns=read(1,9),knots=read(2,9),meta=read(3,0);
    NumericVector out(15);
    int rc=pn_ordinary_resume(REAL(data),n,d,bits,fresh?std::min(cap,50000):extra,p[0],
                  p[1],p[2],p[3],p[4],REAL(slabs),out.begin(),nodes,columns,knots,meta,c[4],c[5],accel?c[6]:0);
    if(rc) return List::create(_["code"]=rc);
    return List::create(_["code"]=0,_["nodes"]=pn_matrix(nodes,16),
                        _["columns"]=pn_matrix(columns,9),_["knots"]=pn_matrix(knots,9),
                        _["meta"]=wrap(meta),_["summary"]=out);
}
