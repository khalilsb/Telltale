#include "cut_graph.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
namespace aero::detail {
LinearBalance solve_graph(std::vector<Row>& rows, int nx, std::vector<double>& phi,
    const std::vector<double>& bc_rhs, double density, double wall_flux,
    double residual_tol, double balance_tol, int max_iterations) {
    const int size = static_cast<int>(rows.size());
    LinearBalance out;
    out.wall_flux = wall_flux;
    // Positive definite shared-face operator; covered cells have identity rows.
    std::vector<double> pivot(size), r(size),z(size),p(size),ap(size);
    for(int k=0;k<size;++k) {
        auto& row=rows[k];
        if(row.diag==0) {row.diag=1; phi[k]=0;}
        pivot[k]=row.diag;
        if(row.west) pivot[k]-=row.west*row.west/pivot[k-1];
        if(row.south) pivot[k]-=row.south*row.south/pivot[k-nx];
        if(!(pivot[k]>0)) throw std::runtime_error("invalid incomplete Cholesky pivot");
    }
    auto apply=[&](const std::vector<double>& v,std::vector<double>& av){
        for(int k=0;k<size;++k) av[k]=rows[k].diag*v[k];
        for(int k=0;k<size;++k) {
            auto edge=[&](int other,double g){av[k]-=g*v[other]; av[other]-=g*v[k];};
            if(rows[k].west) edge(k-1,rows[k].west);
            if(rows[k].south) edge(k-nx,rows[k].south);
        }
    };
    auto dot=[](const auto& a,const auto& b){return std::inner_product(a.begin(),a.end(),b.begin(),0.);};
    double last=0;
    for(int it=0;;++it) {
        apply(phi,ap);
        out.residual=0;
        long double far=0;
        for(int k=0;k<size;++k) {
            r[k]=rows[k].rhs-ap[k];
            out.residual=std::max(out.residual,std::abs(r[k])*density);
            if(rows[k].boundary) far+=bc_rhs[k]-rows[k].boundary*phi[k];
        }
        out.farfield_flux=density*double(far);
        out.imbalance=std::abs(out.farfield_flux+out.wall_flux);
        out.iterations=it;
        out.converged=out.residual<=residual_tol && out.imbalance<=balance_tol;
        if(out.converged || it==max_iterations) break;
        // IC(0) triangular solves on the Cartesian graph.
        for(int k=0;k<size;++k) {
            z[k]=r[k];
            if(rows[k].west) z[k]+=rows[k].west*z[k-1];
            if(rows[k].south) z[k]+=rows[k].south*z[k-nx];
            z[k]/=pivot[k];
        }
        for(int k=size-1;k>=0;--k) {
            if(rows[k].west) z[k-1]+=rows[k].west*z[k]/pivot[k-1];
            if(rows[k].south) z[k-nx]+=rows[k].south*z[k]/pivot[k-nx];
        }
        double rz=dot(r,z), beta=it?rz/last:0;
        for(int k=0;k<size;++k) p[k]=z[k]+beta*p[k];
        apply(p,ap);
        double step=rz/dot(p,ap);
        if(!std::isfinite(step)) throw std::runtime_error("linear solve breakdown");
        for(int k=0;k<size;++k) phi[k]+=step*p[k];
        last=rz;
    }
    return out;
}
}
