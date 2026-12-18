#include <catch2/catch_all.hpp>
#include <utilities/OptimizerStopping.hpp>
#include <cmath>
#include <vector>

namespace {
struct Objective { int evaluations=0; bool flat=false; };
double likelihood(const std::vector<double>&x,std::vector<double>&,void *ptr) {
    auto &state=*static_cast<Objective*>(ptr);
    ++state.evaluations;
    if(state.flat) return -336192.07626256102;
    const double a=(x[0]-81.925034737216)/100.;
    const double b=(x[1]-428.864351123)/1000.;
    const double c=x[2]-.955287977;
    return std::exp(-(a*a+b*b+c*c));
}
void bounds(nlopt::opt &optimizer) {
    optimizer.set_lower_bounds({.0001,1.,.1});
    optimizer.set_upper_bounds({100000.,20000.,2.});
}
}
TEST_CASE("MLE disables parameter stopping even on a reused optimizer", "[optimizer]") {
    nlopt::opt optimizer(nlopt::LN_BOBYQA,3);
    optimizer.set_xtol_rel(1e-2);
    optimizer.set_xtol_abs(std::vector<double>{1.,2.,3.});
    exageostat::utilities::ConfigureMLEStopping(optimizer,1e-9,2000);
    REQUIRE(optimizer.get_ftol_abs()==1e-9);
    REQUIRE(optimizer.get_xtol_rel()==0.0);
    for(double tolerance:optimizer.get_xtol_abs()) REQUIRE(tolerance==0.0);
    REQUIRE(optimizer.get_maxeval()==2000);
}
TEST_CASE("MLE smooth likelihood reaches function tolerance", "[optimizer]") {
    Objective state;
    nlopt::opt optimizer(nlopt::LN_BOBYQA,3); bounds(optimizer);
    exageostat::utilities::ConfigureMLEStopping(optimizer,1e-9,2000);
    optimizer.set_max_objective(likelihood,&state);
    std::vector<double> theta{400.,1000.,.5}; double optimum;
    REQUIRE(optimizer.optimize(theta,optimum)==nlopt::FTOL_REACHED);
    REQUIRE(state.evaluations<2000);
    REQUIRE(optimum>=1.-1e-6);
}
TEST_CASE("MLE flat likelihood consumes its evaluation budget", "[optimizer]") {
    for(int budget: {1,25}) {
        CAPTURE(budget);
        Objective state; state.flat=true;
        nlopt::opt optimizer(nlopt::LN_BOBYQA,3); bounds(optimizer);
        exageostat::utilities::ConfigureMLEStopping(optimizer,1e-9,budget);
        optimizer.set_max_objective(likelihood,&state);
        std::vector<double> theta{400.,1000.,.5}; double optimum;
        REQUIRE(optimizer.optimize(theta,optimum)==nlopt::MAXEVAL_REACHED);
        REQUIRE(state.evaluations==budget);
    }
}
