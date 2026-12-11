#include <catch2/catch_all.hpp>
#include <utilities/OptimizerStopping.hpp>
#include <cmath>
#include <vector>

namespace {
struct Objective { int evaluations=0; int shape=0; };
double likelihood(const std::vector<double>&x,std::vector<double>&,void *ptr) {
    auto &state=*static_cast<Objective*>(ptr);
    ++state.evaluations;
    if(state.shape==0) return -336192.07626256102;
    const double a=(x[0]-81.925034737216)/100.;
    const double b=(x[1]-428.864351123)/1000.;
    const double c=x[2]-.955287977;
    const double value=-(a*a+b*b+c*c);
    return state.shape==2 ? std::round(value*1e7)/1e7 : value;
}
}
TEST_CASE("MLE stops on flat likelihoods without losing an improving optimum", "[optimizer]") {
    for(int shape=0;shape<3;++shape) {
        CAPTURE(shape);
        Objective state; state.shape=shape;
        nlopt::opt optimizer(nlopt::LN_BOBYQA,3);
        optimizer.set_lower_bounds({.0001,1.,.1});
        optimizer.set_upper_bounds({100000.,20000.,2.});
        exageostat::utilities::ConfigureMLEStopping(optimizer,1e-9,2000);
        optimizer.set_max_objective(likelihood,&state);
        std::vector<double> theta{400.,1000.,.5}; double optimum;
        const auto status=optimizer.optimize(theta,optimum);
        REQUIRE((status==nlopt::FTOL_REACHED || status==nlopt::XTOL_REACHED));
        REQUIRE(state.evaluations<2000);
        if(shape!=0) REQUIRE(optimum>=-1e-6);
    }
}
TEST_CASE("MLE evaluation cap remains distinct from convergence", "[optimizer]") {
    Objective state; state.shape=1;
    nlopt::opt optimizer(nlopt::LN_BOBYQA,3);
    optimizer.set_lower_bounds({.0001,1.,.1});
    optimizer.set_upper_bounds({100000.,20000.,2.});
    exageostat::utilities::ConfigureMLEStopping(optimizer,1e-9,1);
    optimizer.set_max_objective(likelihood,&state);
    std::vector<double> theta{400.,1000.,.5}; double optimum;
    REQUIRE(optimizer.optimize(theta,optimum)==nlopt::MAXEVAL_REACHED);
    REQUIRE(state.evaluations==1);
}
