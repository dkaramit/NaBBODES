#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>
#include "../RKF/RKF.hpp"
#include "../Rosenbrock/Rosenbrock.hpp"

template<class Solver>
bool check(const char* name, Solver& solver) {
    // An invalid reset before integration must not disturb the initial state.
    try {
        solver.reset({}, 4.);
        std::cerr << name << ": accepted empty initial conditions\n";
        return false;
    } catch (const std::logic_error&) {}
    solver.solve();
    if (solver.get_t().back() != 0.25 ||
        std::abs(solver.get_solution(0).back() - 1.25) > 1e-6) {
        std::cerr << name << ": failed reset changed initial state\n";
        return false;
    }
    const auto time = solver.get_t();
    const auto values = solver.get_solution(0);
    const auto errors = solver.get_error(0);
    const auto old_step = solver.get_current_step_size();
    const auto initial_step = solver.get_parameters().initial_step_size;
    bool threw = false;
    try {
        solver.reset({1., 2.}, 4.);
    } catch (const std::logic_error&) {
        threw = true;
    }
    if (!threw || solver.get_t() != time || solver.get_solution(0) != values ||
        solver.get_error(0) != errors || solver.get_current_step_size() != old_step ||
        solver.get_parameters().initial_step_size != initial_step) {
        std::cerr << name << ": failed reset changed completed solution\n";
        return false;
    }
    solver.reset({2.}, 0.5);
    solver.solve();
    if (solver.get_t().back() != 0.5 ||
        std::abs(solver.get_solution(0).back() - 2.5) > 1e-6) {
        std::cerr << name << ": valid reset/solve failed\n";
        return false;
    }
    std::cout << name << ": pass\n";
    return true;
}

int main() {
    auto rhs = [](auto& lhs, const auto&, const auto&) { lhs[0] = 1.; };
    rkf::Solver<double> rk(rhs, {1.}, 0.25);
    rosenbrock::Solver<double> ros(rhs, {1.}, 0.25);
    const bool a = check("RKF", rk);
    const bool b = check("Rosenbrock", ros);
    rkf::Solver<double, rkf::DormandPrince<double>, rkf::step_controllers::simple>
        rk_simple(rhs, {1.}, 0.25);
    rosenbrock::Solver<double, rosenbrock::RODAS5<double>, rosenbrock::step_controllers::simple>
        ros_simple(rhs, {1.}, 0.25);
    const bool c = check("RKF simple", rk_simple);
    const bool d = check("Rosenbrock simple", ros_simple);
    return !(a && b && c && d);
}
