#pragma once

#include <array>
#include <cmath>
#include <algorithm>
#include <TD.hpp>

class TD;

template<int order>
class ADRC {
public:
	typedef float numeric_type;
	typedef double precise_numeric_type;
public:
	// System configuration
	numeric_type dt; //T
	numeric_type controller_bandwidth; //omega cl
	numeric_type observer_bandwidth_factor; //keso
	numeric_type plant_gain; //b0
	numeric_type output_max, output_min; 
public:
	// Gains and matrices
	numeric_type zeso, k1b0;
	//alpha: gains for c (combined output of the feedback transfer function)
	//beta: gains for ulim (limited input of the plant)
	//gamma: gains for y (plant output)
	std::array<numeric_type, order+1> alpha, beta, gamma;
	std::array<numeric_type, order+1> observer_states; //x

	TD* tracking_differentiator = nullptr;

	constexpr void compute_gains()
	{
		zeso = expf(-observer_bandwidth_factor*controller_bandwidth*dt);
		numeric_type zeso2 = zeso*zeso;
		numeric_type num_samples = controller_bandwidth*dt;
		switch (order)
		{
		case 1:
			{
				alpha[0] = -2*zeso;
				alpha[1] = zeso2;
				numeric_type negative_pole = 1-zeso;
				negative_pole = negative_pole * negative_pole;
				beta[1] = -num_samples*zeso2;
				beta[0] = -beta[1]-negative_pole;
				numeric_type ygain = 1/(plant_gain*dt);
				gamma[0] = ygain * (num_samples*(1-zeso2) + negative_pole);
				gamma[1] = ygain * (2*num_samples*(zeso2-zeso) - negative_pole);

				k1b0 = controller_bandwidth / plant_gain;
			}
			break;
		case 2:
			{
				numeric_type zeso3 = zeso*zeso2;
				alpha[0] = -3*zeso;
				alpha[1] = 3*zeso2;
				alpha[2] = -zeso3;
				numeric_type positive_pole = 1+zeso;
				positive_pole = positive_pole*positive_pole*positive_pole;
				numeric_type negative_pole = 1-zeso;
				negative_pole = negative_pole*negative_pole*negative_pole;
				beta[2] = (num_samples*zeso3*(4-num_samples))/2;
				beta[0] = (num_samples*positive_pole - negative_pole)/2 - beta[2];
				beta[1] = (-num_samples*positive_pole - negative_pole)/2;
				numeric_type ns2 = num_samples*num_samples;
				numeric_type ygain = 1/(plant_gain*dt*dt);
				gamma[0] = ygain * (ns2*(1-zeso3) + 3*num_samples*(1-zeso-zeso2+zeso3) + negative_pole);
				gamma[1] = ygain * (3*ns2*(-zeso+zeso3) + 4*num_samples*(-1+3*zeso2-2*zeso3) - 2*negative_pole);
				gamma[2] = ygain * (3*ns2*(zeso2-zeso3) + num_samples*(1+3*zeso-9*zeso2+5*zeso3) + negative_pole);
				k1b0 = controller_bandwidth*controller_bandwidth/plant_gain;
			}
			break;
		
		default:
			break;
		}
	}
	
	constexpr numeric_type saturate(numeric_type u)
	{
		return std::clamp(u, output_min, output_max);
	}

public:
	// Constructor

	constexpr ADRC(numeric_type in_dt = 1e-3f, numeric_type in_controller_bandwidth = 100.f, numeric_type in_observer_bandwidth_factor = 5.f, numeric_type in_plant_gain = 1)
		:dt(in_dt), controller_bandwidth(in_controller_bandwidth), observer_bandwidth_factor(in_observer_bandwidth_factor), plant_gain(in_plant_gain)
	{
		compute_gains();
	}
	
	// Step method
	numeric_type step(numeric_type reference, numeric_type output)
	{

		numeric_type filtered = reference;

		if (tracking_differentiator != nullptr)
		{
			tracking_differentiator->update(reference);
			filtered = tracking_differentiator->y;
		}
		//y: controlled variable (output of the plant)
		//u: output of ADRC
		//r: target
		//observer_state[i] = xi+1

		numeric_type c = output*gamma[0]+observer_states[0];
		numeric_type u = filtered*k1b0-c;
		numeric_type u_lim = saturate(u);
		for (size_t i = 0; i < order; i++)
		{
			observer_states[i] = output*gamma[i+1] + u_lim*beta[i] + observer_states[i+1] - alpha[i]*c;
		}
		observer_states[order] = u_lim*beta[order] - alpha[order]*c;
		return u_lim;
	}

	void instant_init(numeric_type reference, numeric_type plant_output, numeric_type plant_input = 0)
	{

		//u : plant input
		//y : plant output
		//r : reference
		numeric_type c = plant_output*k1b0-plant_input;
		observer_states[order] = -alpha[order]*c + beta[order]*plant_input;
		for (size_t i = 0; i < order; i++)
		{
			int index = order -1 - i;
			observer_states[index] = observer_states[index+1] - alpha[index]*c + beta[index]*plant_input + gamma[index]*plant_output;
		}
	}
	
	// Set TD method
	void setTD(TD* tracking_differentiator = nullptr)
	{
		this->tracking_differentiator = tracking_differentiator;
	}
};