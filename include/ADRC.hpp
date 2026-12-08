#pragma once

#include <array>
#include <string>
#include <limits>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <TD.hpp>

class TD;

template<int n, int NADRC, int numObservers, int inputDelaySteps>
class ADRC {
public:
	typedef float numeric_type;
	typedef double precise_numeric_type;
public:
	// System configuration
	//int n; //system order
	numeric_type dT;
public:
	// Gains and matrices
	std::array<numeric_type, numObservers * NADRC> Ld; //Observer gains, len = numObservers * NADRC
	std::array<numeric_type, n> K; //Controller gains, len = n
	std::array<numeric_type, numObservers * NADRC * NADRC> Ad_data; //len = numObservers * NADRC * NADRC
	std::array<numeric_type, numObservers * NADRC> Beso; //len = numObservers * NADRC
	std::array<numeric_type, NADRC> Bd; //len = NADRC
	//int NADRC;
	
	// ESO configuration
	numeric_type b0;
	numeric_type omega_c;
	std::array<numeric_type, numObservers> omega_o; //len = numObservers
	//int numObservers;
	std::array<int, n> estimateLayers; // len = n
	
	// State variables
	std::array<numeric_type, numObservers * NADRC> observerStates; //len = NADRC*numObservers
	numeric_type uPrev;
	
	// Cascaded ADRC
	bool useCascaded;
	
	// Saturation
	numeric_type uMin;
	numeric_type uMax;
	
	// Input delay handling
	//int inputDelaySteps; // = InputDelay/dT
	std::array<numeric_type, inputDelaySteps> uHistory; //len = inputDelaySteps
	
	// Tracking differentiator (optional)
	TD* TD_obj;
	
	bool explicitObserverGains;

	template<int s>
	constexpr std::array<numeric_type, s*s> matmul(const std::array<numeric_type, s*s> &a, const std::array<numeric_type, s*s> &b)
    {
        std::array<ADRC::numeric_type, s*s> c;
        for (int i = 0; i < s; ++i)
            for (int k = 0; k < s; ++k)
                for (int j = 0; j < s; ++j)
                    c[i * s + j] += a[i * s + k] * b[k * s + j];
        return c;
    }

	template <int s>
	constexpr std::array<numeric_type, s*s> expm(const std::array<numeric_type, s*s>& A, numeric_type dt)
	{
		std::array<numeric_type, s*s> result;
		for (int i = 0; i < s; ++i)
			result[i * s + i] = 1;
		std::array<numeric_type, s*s> term = result, scaled = A;
		for (numeric_type &v : scaled)
			v *= dt;
		numeric_type inverseFactorial = 1.0;
		for (int k = 1; k <= 20; ++k)
		{
			term = matmul<s>(term, scaled);
			inverseFactorial /= k;
			for (int i = 0; i < s * s; ++i)
				result[i] += term[i] * inverseFactorial;
		}
		return result;
	}

	template<int s>
	constexpr std::array<numeric_type, s*s> matrixInverse(const std::array<numeric_type, s*s>& input)
	{
		std::array<precise_numeric_type, s*s> a;
		for (size_t i = 0; i < s*s; ++i)
			a[i] = static_cast<precise_numeric_type>(input[i]);
		std::array<precise_numeric_type, s*s> inv;
		inv.fill(0.0);
		for (int i = 0; i < s; ++i)
			inv[i * s + i] = 1;
		for (int i = 0; i < s; ++i)
		{
			int p = i;
			for (int j = i + 1; j < s; ++j)
				if (std::abs(a[j * s + i]) > std::abs(a[p * s + i]))
					p = j;
			if (std::abs(a[p * s + i]) < 1e-30L)
			{
				//throw std::runtime_error("Observer controllability matrix is singular");
			}
			for (int j = 0; j < s; ++j)
			{
				std::swap(a[i * s + j], a[p * s + j]);
				std::swap(inv[i * s + j], inv[p * s + j]);
			}
			precise_numeric_type d = a[i * s + i];
			for (int j = 0; j < s; ++j)
			{
				a[i * s + j] /= d;
				inv[i * s + j] /= d;
			}
			for (int k = 0; k < s; ++k)
				if (k != i)
				{
					d = a[k * s + i];
					for (int j = 0; j < s; ++j)
					{
						a[k * s + j] -= d * a[i * s + j];
						inv[k * s + j] -= d * inv[i * s + j];
					}
				}
		}
		std::array<numeric_type, s*s> result;
		for (size_t i = 0; i < inv.size(); ++i)
			result[i] = static_cast<numeric_type>(inv[i]);
		return result;
	}

	// Private methods
	constexpr void computeESOGains()
	{
		std::array<numeric_type, NADRC*NADRC> A;
		std::array<numeric_type, NADRC> B, C;

		for (int i = 0; i < n; ++i)
			A[i * NADRC + i + 1] = 1;

		B[n - 1] = b0;
		C[0] = 1;

		std::array<numeric_type, NADRC*NADRC> full = expm<NADRC>(A, dT);
		std::array<numeric_type, (NADRC + 1) * (NADRC + 1)> aug;

		for (int i = 0; i < NADRC; ++i)
			for (int j = 0; j < NADRC; ++j)
				aug[i * (NADRC + 1) + j] = A[i * NADRC + j];
		for (int i = 0; i < NADRC; ++i)
			aug[i * (NADRC + 1) + NADRC] = B[i];

		std::array<numeric_type, (NADRC + 1) * (NADRC + 1)> discrete = expm<NADRC+1>(aug, dT);
		for (int i = 0; i < NADRC; ++i)
			Bd[i] = discrete[i * (NADRC + 1) + NADRC];


		for (int layer = 0; layer < numObservers; ++layer)
		{
			numeric_type z = std::exp(-omega_o[layer] * dT);
			std::array<numeric_type, NADRC+1> desired;
			desired[0] = 1;

			for (int i = 0; i < NADRC; ++i)
			{
				std::array<numeric_type, NADRC+1> next = desired;
				for (int j = 0; j <= i; ++j)
					next[j + 1] -= z * desired[j];
				desired = next;
			}

			std::array<numeric_type, NADRC*NADRC> dual, cb;
			for (int i = 0; i < NADRC; ++i)
			{
				cb[i * NADRC] = full[i];
				for (int j = 0; j < NADRC; ++j)
					dual[i * NADRC + j] = full[j * NADRC + i];
			}

			std::array<numeric_type, NADRC*NADRC> ctrl, power;
			for (int i = 0; i < NADRC; ++i)
				power[i * NADRC + i] = 1;
			for (int col = 0; col < NADRC; ++col)
			{
				std::array<numeric_type, NADRC> v;
				for (int i = 0; i < NADRC; ++i)
					for (int j = 0; j < NADRC; ++j)
						v[i] += power[i * NADRC + j] * cb[j * NADRC + 0];
				for (int i = 0; i < NADRC; ++i)
					ctrl[i * NADRC + col] = v[i];
				power = matmul<NADRC>(power, dual);
			}
			std::array<numeric_type, NADRC*NADRC> poly = power;
			for (int term = 1; term <= NADRC; ++term)
			{
				std::array<numeric_type, NADRC * NADRC> p;
				p.fill(0);
				for (int i = 0; i < NADRC; ++i)
					p[i * NADRC + i] = 1;
				for (int q = 0; q < NADRC - term; ++q)
					p = matmul<NADRC>(p, dual);
				for (int i = 0; i < NADRC * NADRC; ++i)
					poly[i] += desired[term] * p[i];
			}
			std::array<numeric_type, NADRC*NADRC> inv = matrixInverse<NADRC>(ctrl);
			std::array<numeric_type, NADRC> gain;
			for (int j = 0; j < NADRC; ++j)
				for (int i = 0; i < NADRC; ++i)
					gain[j] += inv[(NADRC - 1) * NADRC + i] * poly[i * NADRC + j];
			if (explicitObserverGains)
				for (int i = 0; i < NADRC; ++i)
					gain[i] = Ld[layer * NADRC + i];
			for (int i = 0; i < NADRC; ++i)
			{
				Ld[layer * NADRC + i] = gain[i];
				for (int j = 0; j < NADRC; ++j)
				{
					Ad_data[layer * NADRC * NADRC + i * NADRC + j] = full[i * NADRC + j] - gain[i] * full[j];
				}
				Beso[layer * NADRC + i] = Bd[i] - gain[i] * Bd[0];
			}
		}
	}
	
	constexpr void computeControllerGains()
	{
		for (int i = 1; i <= n; ++i)
		{
			int c = factorial(n) / (factorial(n - i) * factorial(i));
			K[n - i] = c * std::pow(omega_c, i);
		}
	}
	
	constexpr numeric_type saturate(numeric_type u)
	{
		return std::clamp(u, uMin, uMax);
	}
	
	constexpr int factorial(int x)
	{
	    int r = 1;
		for (int i = 2; i <= x; ++i)
			r *= i;
		return r;
	}

public:
	// Constructor
	constexpr ADRC(numeric_type Tsettle_val = 1.0, 
		numeric_type kob_val = 10.0, 
		numeric_type b0_val = 1.0,
		numeric_type uMin_val = -std::numeric_limits<numeric_type>::infinity(),
		numeric_type uMax_val = std::numeric_limits<numeric_type>::infinity(),
		numeric_type dT_val = 0.01,
		std::array<numeric_type, NADRC> XhatInit = {},
		numeric_type uInit = 0.0,
		numeric_type Ke_val = 1.0,
		TD* tracking_differentiator = nullptr,
		bool useCascaded_val = false)
	{

		omega_c = 2.0 * (n + 1) / Tsettle_val;
		omega_o.fill(2.0 * (n + 1) * kob_val / Tsettle_val);
		b0 = b0_val / Ke_val;
		uMin = uMin_val;
		uMax = uMax_val;
		dT = dT_val;
		reset(XhatInit, uInit);
		TD_obj = tracking_differentiator;
		useCascaded = useCascaded_val || numObservers > 1;
		computeESOGains();
		computeControllerGains();
		estimateLayers.fill(numObservers);
	}

	constexpr ADRC(numeric_type omega_c_val, std::array<numeric_type, numObservers> omega_o_val,
		numeric_type b0_val = 1.0,
		numeric_type uMin_val = -std::numeric_limits<numeric_type>::infinity(),
		numeric_type uMax_val = std::numeric_limits<numeric_type>::infinity(),
		numeric_type dT_val = 0.01,
		std::array<numeric_type, NADRC> XhatInit = {},
		numeric_type uInit = 0.0,
		TD* tracking_differentiator = nullptr,
		bool useCascaded_val = false,
		std::array<int, n> estimateLayers_val = {},
		std::array<numeric_type, numObservers*NADRC> observerGains = {},
		std::array<numeric_type, n> controllerGains = {})
	{

		omega_c = omega_c_val;
		omega_o = omega_o_val;
		b0 = b0_val;
		uMin = uMin_val;
		uMax = uMax_val;
		dT = dT_val;
		reset(XhatInit, uInit);
		TD_obj = tracking_differentiator;
		useCascaded = useCascaded_val || numObservers > 1;
		for (int layer : estimateLayers_val)
			if (layer < 1 || layer > numObservers)
				throw std::invalid_argument("estimateLayers is out of range");
		estimateLayers = estimateLayers_val;

		computeESOGains();
		computeControllerGains();
		Ld = observerGains;
		computeESOGains();
		K = controllerGains;
	}
	
	// Step method
	numeric_type step(numeric_type reference, numeric_type output, std::array<numeric_type, n> refDerivatives = {})
	{

		std::array<numeric_type, n> refs;
		numeric_type filtered = reference;

		if (TD_obj != nullptr)
		{
			TD_obj->update(reference);
			filtered = TD_obj->y;
			refs[0] = (TD_obj->yd);
			if (n >= 2)
				refs[1] = (TD_obj->ydd);
		}
		else
		{
			refs = refDerivatives;
		}

		numeric_type delayed = uHistory[0];
		for (int layer = 0; layer < numObservers; ++layer)
		{
			std::array<numeric_type, NADRC> next;
			numeric_type input = layer == 0 ? output : observerStates[layer * NADRC - NADRC];
			for (int i = 0; i < NADRC; ++i)
			{
				numeric_type value = Ld[layer * NADRC + i] * input + Beso[layer * NADRC + i] * delayed;
				for (int j = 0; j < NADRC; ++j)
					value += Ad_data[layer * NADRC * NADRC + i * NADRC + j] * observerStates[layer * NADRC + j];
				if (layer > 0 && i == n - 1)
					for (int prior = 0; prior < layer; ++prior)
						value += dT * observerStates[prior * NADRC + n];
				next[i] = value;
			}
			std::copy(next.begin(), next.end(), observerStates.begin() + layer * NADRC);
		}
		std::array<numeric_type, n> r;
		r[0] = filtered;
		for (int i = 0; i < std::min(n - 1, (int)refs.size()); ++i)
			r[i + 1] = refs[i];
		numeric_type nth = refs.size() >= (size_t)n ? refs[n - 1] : 0.0;
		numeric_type u = nth - getEstimatedDisturbance();

		for (int i = 0; i < n; ++i)
			u += K[i] * (r[i] - observerStates[(estimateLayers[i] - 1) * NADRC + i]);
		u = saturate(u / b0);
		std::rotate(uHistory.begin(), uHistory.begin() + 1, uHistory.end());

		uHistory.back() = u;
		uPrev = u;
		return u;
	}
	
	// Reset method
	constexpr void reset(std::array<numeric_type, NADRC> XhatInit = {}, numeric_type uInit = 0.0)
	{
		for (int layer = 0; layer < numObservers; ++layer)
			std::copy(XhatInit.begin(), XhatInit.end(), observerStates.begin() + layer * NADRC);

		uPrev = uInit;
		uHistory.fill(uInit);
		if (TD_obj != nullptr)
		{
			TD_obj->reset(0.0);
		}
	}
	
	// Set TD method
	void setTD(TD* tracking_differentiator = nullptr)
	{
		TD_obj = tracking_differentiator;
	}
	
	// Set saturation
	void setSaturation(numeric_type uMin_val, numeric_type uMax_val)
	{
		uMin = uMin_val;
		uMax = uMax_val;
	}
	
	// Set input delay
	constexpr numeric_type getInputDelay()
	{
		return inputDelaySteps*dT;
	}
	
	// Update tuning
	void updateTuning(numeric_type Tsettle_val, numeric_type kob_val)
	{
		omega_c = Tsettle_val;
		omega_o.fill(kob_val);

		computeESOGains();
		computeControllerGains();
	}
	
	// Get estimated disturbance
	numeric_type getEstimatedDisturbance()
	{
		numeric_type result = 0;
		for (int layer = 0; layer < numObservers; ++layer)
			result += observerStates[layer * NADRC + n];
		return result;
	}
	
	// Get estimated states
	std::array<numeric_type, n+1> getEstimatedStates()
	{
		std::array<numeric_type, n+1> result;

		for (int i = 0; i < n; ++i)
			result[i] = observerStates[(estimateLayers[i] - 1) * NADRC + i];
		result[n] = getEstimatedDisturbance();
		return result;
	}
	
	std::array<numeric_type, NADRC> getObserverStates(int layer = 0)
	{
		return std::array(observerStates.begin() + layer * NADRC, observerStates.begin() + (layer+1)*NADRC);
	}
};