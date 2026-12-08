#include "ADRC.hpp"
#include "TD.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

#if 0
namespace
{
    std::vector<ADRC::numeric_type> matmul(const std::vector<ADRC::numeric_type> &a, const std::vector<ADRC::numeric_type> &b, int n)
    {
        std::vector<ADRC::numeric_type> c(n * n, 0.0);
        for (int i = 0; i < n; ++i)
            for (int k = 0; k < n; ++k)
                for (int j = 0; j < n; ++j)
                    c[i * n + j] += a[i * n + k] * b[k * n + j];
        return c;
    }
}

ADRC::ADRC(int systemOrder) : n(systemOrder), dT(0.01), NADRC(systemOrder + 1), b0(1.0),
                              omega_c(4.0), numObservers(1), uPrev(0.0), uMin(-std::numeric_limits<numeric_type>::infinity()),
                              uMax(std::numeric_limits<numeric_type>::infinity()), inputDelaySteps(0),
                              useTD(false), TD_obj(nullptr), isInitialized(false), explicitObserverGains(false)
{
    if (systemOrder < 1 || systemOrder > 10)
        throw std::invalid_argument("System order must be between 1 and 10");
    observerStates.assign(NADRC, 0.0);
    omega_o.assign(1, 40.0);
    estimateLayers.assign(n, 1);
    uHistory.assign(1, 0.0);
    TD_obj = nullptr;
}

void ADRC::initialize(numeric_type omega_c_val, std::vector<numeric_type> omega_o_val,
                      numeric_type b0_val, numeric_type uMin_val, numeric_type uMax_val,
                      numeric_type dT_val, std::vector<numeric_type> XhatInit, numeric_type uInit,
                      numeric_type inputDelay, TD* tracking_differentiator, bool useCascaded_val,
                      int numObservers_val, std::vector<int> estimateLayers_val,
                      std::vector<numeric_type> observerGains,
                      std::vector<numeric_type> controllerGains)
{
    if (omega_c_val <= 0 || dT_val <= 0 || inputDelay < 0 || numObservers_val < 1)
        throw std::invalid_argument("Invalid ADRC initialization parameter");
    if (omega_o_val.size() == 1)
        omega_o_val.assign(numObservers_val, omega_o_val[0]);
    if ((int)omega_o_val.size() != numObservers_val)
        throw std::invalid_argument("omega_o must be scalar or contain one value per observer");
    for (numeric_type value : omega_o_val)
        if (value <= 0)
            throw std::invalid_argument("omega_o must be positive");
    if (XhatInit.empty())
        XhatInit.assign(NADRC, 0.0);
    if ((int)XhatInit.size() != NADRC)
        throw std::invalid_argument("XhatInit has wrong length");
    if (estimateLayers_val.empty())
        estimateLayers_val.assign(n, numObservers_val);
    if ((int)estimateLayers_val.size() != n)
        throw std::invalid_argument("estimateLayers has wrong length");
    for (int layer : estimateLayers_val)
        if (layer < 1 || layer > numObservers_val)
            throw std::invalid_argument("estimateLayers is out of range");

    omega_c = omega_c_val;
    omega_o = omega_o_val;
    numObservers = numObservers_val;
    estimateLayers = estimateLayers_val;
    b0 = b0_val;
    dT = dT_val;
    uMin = uMin_val;
    uMax = uMax_val;
    useCascaded = useCascaded_val || numObservers > 1;

    observerStates.resize(NADRC * numObservers);
    for (int layer = 0; layer < numObservers; ++layer)
        std::copy(XhatInit.begin(), XhatInit.end(), observerStates.begin() + layer * NADRC);
    uPrev = uInit;
    inputDelaySteps = std::max(0, (int)std::round(inputDelay / dT));
    uHistory.assign(inputDelaySteps + 1, uInit);
    Ld.clear();
    explicitObserverGains = !observerGains.empty();

    computeESOGains();
    computeControllerGains();

    if (!observerGains.empty())
    {
        if ((int)observerGains.size() != NADRC * numObservers)
            throw std::invalid_argument("observerGains has wrong size");
        Ld = observerGains;
        computeESOGains();
    }
    if (!controllerGains.empty())
    {
        if ((int)controllerGains.size() != n)
            throw std::invalid_argument("controllerGains has wrong length");
        K = controllerGains;
    }
    TD_obj = tracking_differentiator;
    isInitialized = true;
}

ADRC::numeric_type ADRC::step(numeric_type reference, numeric_type output, std::vector<numeric_type> refDerivatives)
{
    if (!isInitialized)
        throw std::runtime_error("Controller must be initialized before use");

    std::vector<numeric_type> refs;
    numeric_type filtered = reference;

    if (useTD)
    {
        TD_obj->update(reference);
        filtered = TD_obj->y;
        refs.push_back(TD_obj->yd);
        if (n >= 2)
            refs.push_back(TD_obj->ydd);
    }

    if (!refDerivatives.empty())
        refs = refDerivatives;

    numeric_type delayed = uHistory[0];
    for (int layer = 0; layer < numObservers; ++layer)
    {
        std::vector<numeric_type> next(NADRC, 0.0);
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
    std::vector<numeric_type> r(n, 0.0);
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

void ADRC::reset(std::vector<numeric_type> XhatInit, numeric_type uInit)
{
    if (XhatInit.empty())
        XhatInit.assign(NADRC, 0.0);
    if ((int)XhatInit.size() != NADRC)
        throw std::invalid_argument("XhatInit has wrong length");

    for (int layer = 0; layer < numObservers; ++layer)
        std::copy(XhatInit.begin(), XhatInit.end(), observerStates.begin() + layer * NADRC);

    uPrev = uInit;
    uHistory.assign(inputDelaySteps + 1, uInit);
    if (useTD)
        TD_obj->reset(0.0);
}

void ADRC::setTD(TD* tracking_differentiator)
{
    TD_obj = tracking_differentiator;
}

void ADRC::setSaturation(numeric_type min, numeric_type max)
{
    uMin = min;
    uMax = max;
}

void ADRC::setInputDelay(numeric_type delay)
{
    inputDelaySteps = std::max(0, (int)std::round(delay / dT));
    uHistory.assign(inputDelaySteps + 1, uPrev);
}

void ADRC::updateTuning(numeric_type oc, numeric_type oo)
{
    omega_c = oc;
    omega_o.assign(numObservers, oo);

    computeESOGains();
    computeControllerGains();
}

std::vector<ADRC::numeric_type> ADRC::getEstimatedStates()
{
    std::vector<numeric_type> result(n + 1);

    for (int i = 0; i < n; ++i)
        result[i] = observerStates[(estimateLayers[i] - 1) * NADRC + i];
    result[n] = getEstimatedDisturbance();
    return result;
}

ADRC::numeric_type ADRC::getEstimatedDisturbance()
{
    numeric_type result = 0;
    for (int layer = 0; layer < numObservers; ++layer)
        result += observerStates[layer * NADRC + n];
    return result;
}

std::vector<ADRC::numeric_type> ADRC::getObserverStates(int layer)
{
    if (layer < 1 || layer > numObservers)
    {
        if (layer == 0)
            return observerStates;

        throw std::invalid_argument("Observer layer is out of range");
    }
    return std::vector<numeric_type>(observerStates.begin() + (layer - 1) * NADRC, observerStates.begin() + layer * NADRC);
}

void ADRC::computeESOGains()
{
    if (Ld.empty())
        Ld.assign(NADRC * numObservers, 0.0);

    std::vector<numeric_type> A(NADRC * NADRC, 0), B(NADRC, 0), C(NADRC, 0);

    for (int i = 0; i < n; ++i)
        A[i * NADRC + i + 1] = 1;

    B[n - 1] = b0;
    C[0] = 1;

    std::vector<numeric_type> full;
    expm(A, full, dT);
    std::vector<numeric_type> aug((NADRC + 1) * (NADRC + 1), 0);

    for (int i = 0; i < NADRC; ++i)
        for (int j = 0; j < NADRC; ++j)
            aug[i * (NADRC + 1) + j] = A[i * NADRC + j];
    for (int i = 0; i < NADRC; ++i)
        aug[i * (NADRC + 1) + NADRC] = B[i];

    std::vector<numeric_type> discrete;
    expm(aug, discrete, dT);
    Bd.assign(NADRC, 0);
    for (int i = 0; i < NADRC; ++i)
        Bd[i] = discrete[i * (NADRC + 1) + NADRC];

    Ad_data.assign(numObservers * NADRC * NADRC, 0);
    Beso.assign(numObservers * NADRC, 0);

    for (int layer = 0; layer < numObservers; ++layer)
    {
        numeric_type z = std::exp(-omega_o[layer] * dT);
        std::vector<numeric_type> desired(NADRC + 1, 0);
        desired[0] = 1;

        for (int i = 0; i < NADRC; ++i)
        {
            std::vector<numeric_type> next = desired;
            for (int j = 0; j <= i; ++j)
                next[j + 1] -= z * desired[j];
            desired = next;
        }

        std::vector<numeric_type> dual(NADRC * NADRC, 0), cb(NADRC * NADRC, 0);
        for (int i = 0; i < NADRC; ++i)
        {
            cb[i * NADRC] = full[i];
            for (int j = 0; j < NADRC; ++j)
                dual[i * NADRC + j] = full[j * NADRC + i];
        }

        std::vector<numeric_type> ctrl(NADRC * NADRC, 0), power(NADRC * NADRC, 0);
        for (int i = 0; i < NADRC; ++i)
            power[i * NADRC + i] = 1;
        for (int col = 0; col < NADRC; ++col)
        {
            std::vector<numeric_type> v(NADRC);
            for (int i = 0; i < NADRC; ++i)
                for (int j = 0; j < NADRC; ++j)
                    v[i] += power[i * NADRC + j] * cb[j * NADRC + 0];
            for (int i = 0; i < NADRC; ++i)
                ctrl[i * NADRC + col] = v[i];
            power = matmul(power, dual, NADRC);
        }
        std::vector<numeric_type> poly = power;
        for (int term = 1; term <= NADRC; ++term)
        {
            std::vector<numeric_type> p(NADRC * NADRC, 0);

            for (int i = 0; i < NADRC; ++i)
                p[i * NADRC + i] = 1;
            for (int q = 0; q < NADRC - term; ++q)
                p = matmul(p, dual, NADRC);
            for (int i = 0; i < NADRC * NADRC; ++i)
                poly[i] += desired[term] * p[i];
        }
        std::vector<numeric_type> inv = matrixInverse(ctrl), gain(NADRC, 0);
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

void ADRC::computeControllerGains()
{
    K.resize(n);
    for (int i = 1; i <= n; ++i)
    {
        int c = factorial(n) / (factorial(n - i) * factorial(i));
        K[n - i] = c * std::pow(omega_c, i);
    }
}

ADRC::numeric_type ADRC::saturate(numeric_type u) { return !std::isfinite(uMin) ? std::min(u, uMax) : !std::isfinite(uMax) ? std::max(u, uMin)
                                                                                                         : std::max(uMin, std::min(u, uMax)); }
int ADRC::factorial(int x)
{
    int r = 1;
    for (int i = 2; i <= x; ++i)
        r *= i;
    return r;
}

std::vector<ADRC::numeric_type> ADRC::matrixInverse(const std::vector<numeric_type> &input)
{
    int s = NADRC;
    std::vector<precise_numeric_type> a(input.size());
    for (size_t i = 0; i < input.size(); ++i)
        a[i] = static_cast<precise_numeric_type>(input[i]);
    std::vector<precise_numeric_type> inv(s * s, 0);
    for (int i = 0; i < s; ++i)
        inv[i * s + i] = 1;
    for (int i = 0; i < s; ++i)
    {
        int p = i;
        for (int j = i + 1; j < s; ++j)
            if (std::abs(a[j * s + i]) > std::abs(a[p * s + i]))
                p = j;
        if (std::abs(a[p * s + i]) < 1e-30L)
            throw std::runtime_error("Observer controllability matrix is singular");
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
    std::vector<numeric_type> result(inv.size());
    for (size_t i = 0; i < inv.size(); ++i)
        result[i] = static_cast<numeric_type>(inv[i]);
    return result;
}

void ADRC::expm(const std::vector<numeric_type> &A, std::vector<numeric_type> &result, numeric_type dt)
{
    int s = (int)std::sqrt((numeric_type)A.size());
    result.assign(s * s, 0);
    for (int i = 0; i < s; ++i)
        result[i * s + i] = 1;
    std::vector<numeric_type> term = result, scaled = A;
    for (numeric_type &v : scaled)
        v *= dt;
    numeric_type inverseFactorial = 1.0;
    for (int k = 1; k <= 20; ++k)
    {
        term = matmul(term, scaled, s);
        inverseFactorial /= k;
        for (int i = 0; i < s * s; ++i)
            result[i] += term[i] * inverseFactorial;
    }
}
#endif