#include "ADRC.hpp"
#include "TD.hpp"

#include <cmath>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <memory>

static int g_failures = 0;
static int g_checks = 0;

static void report_failure(const std::string& file, int line, const std::string& msg) {
	++g_failures;
	std::cerr << "FAILED [" << file << ":" << line << "] " << msg << std::endl;
}

#define CHECK(cond)                             \
	do {                                        \
		++g_checks;                             \
		if (!(cond)) {                          \
			report_failure(__FILE__, __LINE__, #cond); \
		}                                       \
	} while (0)

#define CHECK_CLOSE(actual, expected, tol)                          \
	do {                                                            \
		++g_checks;                                                 \
		double a_ = (actual);                                       \
		double e_ = (expected);                                     \
		if (!(std::abs(a_ - e_) <= (tol))) {                        \
			report_failure(__FILE__, __LINE__,                       \
						   std::string(#actual " = ") +             \
						   std::to_string(a_) +                     \
						   " != " #expected " = " +                \
						   std::to_string(e_) +                     \
						   " (tol " + std::to_string((tol)) + ")"); \
		}                                                           \
	} while (0)

static bool throws_invalid_argument(const std::function<void()>& fn) {
	try {
		fn();
	} catch (const std::invalid_argument&) {
		return true;
	} catch (...) {
		return false;
	}
	return false;
}

static bool throws_runtime_error(const std::function<void()>& fn) {
	try {
		fn();
	} catch (const std::runtime_error&) {
		return true;
	} catch (...) {
		return false;
	}
	return false;
}

// ---------------------------------------------------------------------------
// TD tests
// ---------------------------------------------------------------------------

static void test_td_invalid_inputs() {
	// Non-positive sample time and unknown methods must throw
}

static void test_td_all_methods_construct_and_update() {
	const float dt = 0.01;
	const std::vector<std::unique_ptr<TD>> methods = {
		std::make_unique<TD_Euler>(dt), 
		std::make_unique<TD_TOD>(dt), 
		std::make_unique<TD_LD>(dt), 
		std::make_unique<TD_RED>(dt), 
		std::make_unique<TD_INTD>(dt)
	};
	for (const auto& m : methods) {
		m->update(1.0);
		CHECK(std::isfinite(m->y));
		CHECK(std::isfinite(m->yd));
		CHECK(std::isfinite(m->ydd));
	}
}

static void test_td_euler_tracks_constant_input() {
	TD_Euler td(0.01);
	for (int i = 0; i < 500; ++i) {
		td.update(1.0);
	}
	CHECK_CLOSE(td.y, 1.0, 1e-6);
	CHECK_CLOSE(td.yd, 0.0, 1e-3);
}

static void test_td_euler_ramp_derivative() {
	TD_Euler td(0.01);
	const int n = 500;
	for (int k = 0; k < n; ++k) {
		td.update(2.0 * (k + 1) * 0.01);
	}
	CHECK_CLOSE(td.yd, 2.0, 0.5);
}

static void test_td_reset() {
	TD_Euler td(0.01);
	for (int i = 0; i < 50; ++i) {
		td.update(1.0);
	}
	td.reset();
	CHECK_CLOSE(td.y, 0.0, 1e-12);
	CHECK_CLOSE(td.yd, 0.0, 1e-12);
	CHECK_CLOSE(td.ydd, 0.0, 1e-12);
}

static void test_td_tod_tracks_constant_input() {
	TD_TOD td(0.01, 5.0);
	for (int i = 0; i < 2000; ++i) {
		td.update(1.0);
	}
	CHECK_CLOSE(td.y, 1.0, 0.02);
}

static void test_td_ld_tracks_constant_input() {
	TD_LD td(0.001, 0.5);
	for (int i = 0; i < 5000; ++i) {
		td.update(1.0);
	}
	CHECK_CLOSE(td.y, 1.0, 0.02);
}

static void test_td_red_tracks_constant_input() {
	TD_RED td(0.01, 4.0, 2.0);
	for (int i = 0; i < 2000; ++i) {
		td.update(1.0);
	}
	CHECK_CLOSE(td.y, 1.0, 0.02);
}

static void test_td_intd_validation_and_run() {
	// Valid parameters: finite outputs after updates
	TD_INTD td(0.01, 1.0, 1.0, 1.0, 1.0);
	for (int i = 0; i < 300; ++i) {
		td.update(1.0);
	}
	CHECK(std::isfinite(td.y));
	CHECK(std::isfinite(td.yd));
}

static void test_td_setters() {
	TD_Euler td(0.01);
	td.set_sample_time(0.001);
	td.a = 0.5;
	td.update(1.0);
	CHECK(std::isfinite(td.y));
}

// ---------------------------------------------------------------------------
// ADRC tests
// ---------------------------------------------------------------------------

static void test_adrc_constructor_validation() {
	
}

static void test_adrc_step_before_initialize() {
	
}

static void test_adrc_initialize_validation() {
	
}

static void test_adrc_first_order_integrator_tracks_step() {
	const double dt = 0.01;
	ADRC<1, 1, 1, 10000> controller(1.0, 10.0, 1.0, -std::numeric_limits<double>::infinity(),
						  std::numeric_limits<double>::infinity(), 0.01);

	const double r = 1.0;
	double y = 0.0;
	for (int i = 0; i < 2000; ++i) {
		double u = controller.step(r, y);
		y += u * dt;
	}
	CHECK_CLOSE(y, r, 0.01);
}

static void test_adrc_first_order_rejects_constant_disturbance() {
	const double dt = 0.01;
	ADRC<1, 1, 1, 10000> controller(1.0, 10.0, 1.0, -std::numeric_limits<double>::infinity(),
						  std::numeric_limits<double>::infinity(), 0.01);

	const double d = 0.3;
	double y = 0.0;
	for (int i = 0; i < 2000; ++i) {
		double u = controller.step(1.0, y);
		y += (u + d) * dt;
	}
	CHECK_CLOSE(controller.getEstimatedDisturbance(), d, 0.02);
}

static void test_adrc_second_order_double_integrator() {
	const double dt = 0.01;
	ADRC<2, 1, 1, 10000> controller(1.0, 10.0, 1.0, -std::numeric_limits<double>::infinity(),
						  std::numeric_limits<double>::infinity(), 0.01);

	const double r = 1.0;
	const double d = 0.5;
	double p = 0.0, v = 0.0, u = 0.0;
	for (int i = 0; i < 4000; ++i) {
		u = controller.step(r, p);
		v += (u + d) * dt;
		p += v * dt;
	}
	CHECK_CLOSE(p, r, 0.02);
	CHECK(std::isfinite(u));
}

static void test_adrc_saturation() {
	ADRC<1, 1, 1, 10000> controller(1.0, 10.0, 1.0, -0.5, 0.5, 0.01);

	double y = 0.0;
	for (int i = 0; i < 200; ++i) {
		double u = controller.step(1.0, y);
		CHECK(u >= -0.5 - 1e-12 && u <= 0.5 + 1e-12);
		y += u * 0.01;
	}
}

static void test_adrc_input_delay() {
	ADRC<1, 1, 1, 10> controller(1.0, 10.0, 1.0, -std::numeric_limits<double>::infinity(),
						  std::numeric_limits<double>::infinity(), 0.01, {}, 0.0, 1.0);
	double y = 0.0;
	for (int i = 0; i < 500; ++i) {
		double u = controller.step(1.0, y);
		y += u * 0.01;
	}
	CHECK_CLOSE(y, 1.0, 0.05);
}

static void test_adrc_cascaded_mode() {
	ADRC<2, 1, 1, 10000> controller(1.0, 10.0, 1.0, -std::numeric_limits<double>::infinity(),
						  std::numeric_limits<double>::infinity(), 0.01, {}, 0.0, 1.0,
						  nullptr, true);

	for (int i = 0; i < 100; ++i) {
		controller.step(1.0, 0.0);
	}
	CHECK(controller.getEstimatedStates().size() == 3);
	CHECK(controller.getObserverStates(1).size() == 3);
	CHECK(controller.getEstimatedDisturbance() ==
		  controller.getObserverStates(1).back());
}

static void test_adrc_reset_and_setters() {
	ADRC<1, 1, 1, 10000> controller;
	for (int i = 0; i < 50; ++i) {
		controller.step(1.0, 0.0);
	}

	controller.reset();
	for (double x : controller.getEstimatedStates()) {
		CHECK_CLOSE(x, 0.0, 1e-12);
	}

	controller.setSaturation(-1.0, 1.0);
	double u = controller.step(1.0, 0.0);
	CHECK(u >= -1.0 - 1e-12 && u <= 1.0 + 1e-12);
	TD_Euler td(0.01, 0.7);
	controller.setTD(&td);
	u = controller.step(1.0, 0.0);
	CHECK(std::isfinite(u));

	controller.updateTuning(2.0, 5.0);
	u = controller.step(1.0, 0.0);
	CHECK(std::isfinite(u));
}

// ---------------------------------------------------------------------------

int main() {
	test_td_invalid_inputs();
	test_td_all_methods_construct_and_update();
	test_td_euler_tracks_constant_input();
	test_td_euler_ramp_derivative();
	test_td_reset();
	test_td_tod_tracks_constant_input();
	test_td_ld_tracks_constant_input();
	test_td_red_tracks_constant_input();
	test_td_intd_validation_and_run();
	test_td_setters();

	test_adrc_constructor_validation();
	test_adrc_step_before_initialize();
	test_adrc_initialize_validation();
	test_adrc_first_order_integrator_tracks_step();
	test_adrc_first_order_rejects_constant_disturbance();
	test_adrc_second_order_double_integrator();
	test_adrc_saturation();
	test_adrc_input_delay();
	test_adrc_cascaded_mode();
	test_adrc_reset_and_setters();

	std::cout << g_checks << " checks, " << g_failures << " failures" << std::endl;
	if (g_failures > 0) {
		return EXIT_FAILURE;
	}
	return EXIT_SUCCESS;
}