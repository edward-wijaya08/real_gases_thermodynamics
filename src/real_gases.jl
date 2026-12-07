using Polynomials
using Makie
using Plots
using CoolProp, Unitful
import Clapeyron as Clp
using Printf

#=
This code is to calculate the properties of gases using the Ideal Gas Law, Van der Waals EoS,
Soave-Redlich-Kwong EoS. and Peng-Robinson EoS.

=#

# Ideal Gas Law

const R = 8314.462u"L * Pa / (mol * K)" # L Pa / (mol K)

function ideal_gas(P, V, T, n::Float64=1.0)
    n = n * u"mol" # mol

    if P === nothing
        P = (n * R * T / V) |> u"MPa"

    elseif V === nothing
        V = n * R * T / P |> u"L"
        println("Calculated Volume")
    end

    @printf("Ideal Gas Law: \nPressure (P): %.3f \nVolume (V): %.3f \nTemperature (T): %.3f \nMoles (n): %.3f \n", P |> u"MPa", V |> u"L", T, n)
end

function van_der_waals(gas::AbstractString, P, V, T, n::Float64=1.0)
    println("\nVan der Waals Equation Properties for $gas:")
    Tc = PropsSI("Tcrit", gas) * u"K" # K
    Pc = PropsSI("Pcrit", gas) * u"Pa" # Pa
    n = n * u"mol" # mol

    a = 27 / 64 * (R^2 * Tc^2) / Pc
    b = R * Tc / (8 * Pc)

    @printf("Critical Temperature (Tc): %.3f \nCritical Pressure (Pc): %.3f \na = %.3f \nb = %.3f \n", Tc, Pc |> u"MPa", a, b)

    if P === nothing
        P = (n * R * T) / (V - n * b) - (a * n^2) / V^2 |> u"MPa"

    elseif V === nothing
        coeffs = [
            ustrip(P),
            ustrip(- (P * b + R * T)),
            ustrip(a),
                ustrip(- a * b)
            ]
        p = Polynomial(reverse(coeffs))
        r = roots(p)
        println("Roots: ", r)
        Vm = [real(z) for z in r if abs(imag(z)) < 1e-12 && real(z) > b]
        Vm = Vm * u"L / mol"
        println("Molar Volume (Vm): ", Vm)
        V = Vm[1] * n
    end

    @printf("\nPressure (P): %.3f \nVolume (V): %.3f \nTemperature (T): %.3f \nMoles (n): %.3f \n", P |> u"MPa", V, T, n)
end

function soave_readlich_kwong(gas::AbstractString, P, V, T, n::Float64=1.0)
    println("\nSoave-Redlich-Kwong Equation Properties for $gas:")
    Tc = PropsSI("Tcrit", gas) * u"K" # K
    Pc = PropsSI("Pcrit", gas) * u"Pa" # Pa
    ω = PropsSI("acentric", gas)
    n = n * u"mol" # mol

    Tr = T / Tc
    α = (1 + (0.48508 + 1.55171 * ω - 0.15613 * ω^2) * (1 - sqrt(Tr)))^2

    a = 0.427480 * (R ^ 2 * Tc^2) / (Pc)
    b = 0.086640 * (R * Tc) / (Pc)

    @printf("\nCritical Temperature (Tc): %.3f \nCritical Pressure (Pc): %.3f \na = %.3f \nb = %.3f \nα = %.3f \n", Tc, Pc |> u"MPa", a, b, α)

    if P === nothing
        Vm = V / n
        P = (R * T) / (Vm - b) - (a * α / (Vm * (Vm + b)))
    elseif V === nothing
        coeffs = [
            ustrip(P),
            ustrip(- R * T),
            ustrip(- (P * b^2 + R * T * b - a * α)),
            ustrip(- a * b * α)
        ]
        p = Polynomial(reverse(coeffs))
        r = roots(p)
        println("Roots: ", r)
        Vm = [real(z) for z in r if abs(imag(z)) < 1e-12 && real(z) > b]
        Vm = Vm * u"L / mol"
        println("Molar Volume (Vm): ", Vm)
        V = Vm[1] * n
    end

    @printf("\nPressure (P): %.3f \nVolume (V): %.3f \nTemperature (T): %.3f \nMoles (n): %.3f \n", P |> u"MPa", V, T, n)
end

function peng_robinson(gas::AbstractString, P, V, T, n::Float64=1.0)
    println("\nPeng-Robinson Equation Properties for $gas:")
    Tc = PropsSI("Tcrit", gas) * u"K" # K
    Pc = PropsSI("Pcrit", gas) * u"Pa" # Pa
    ω = PropsSI("acentric", gas)
    n = n * u"mol" # mol

    Tr = T / Tc
    α = (1 + (0.37464 + 1.54226 * ω - 0.26992 * ω^2) * (1 - sqrt(Tr)))^2
    a = 0.45724 * (R^2 * Tc^2) / (Pc)
    b = 0.07780 * (R * Tc) / (Pc)

    @printf("\nCritical Temperature (Tc): %.3f \nCritical Pressure (Pc): %.3f \na = %.3f \nb = %.3f \nα = %.3f \n", Tc, Pc |> u"MPa", a, b, α)

    if P === nothing
        Vm = V / n
        P = (R * T) / (Vm - b) - (a * α / (Vm^2 + 2 * b * Vm - b^2))
    elseif V === nothing
        coeffs = [
            ustrip(P),
            ustrip(P * b - R * T),
            ustrip(a * α - 3 * P * b^2 - 2 * R * T * b),
            ustrip(P * b^3 - a * α * b + R * T *b^2)
        ]
        p = Polynomial(reverse(coeffs))
        r = roots(p)
        println("Roots: ", r)
        Vm = [real(z) for z in r if abs(imag(z)) < 1e-12 && real(z) > b]
        Vm = Vm * u"L / mol"
        println("Molar Volume (Vm): ", Vm)
        V = Vm[1] * n
    end
    @printf("\nPressure (P): %.3f \nVolume (V): %.3f \nTemperature (T): %.3f \nMoles (n): %.3f \n", P |> u"MPa", V, T, n)
end

P = 5.0u"MPa" |> u"Pa"
#V = 1e-3u"m^3" |> u"L"
T = 400.0u"°C" |> u"K"
n = 20.0

ideal_gas(P, nothing, T, n)

van_der_waals("Methane", P, nothing, T, n)

soave_readlich_kwong("Methane", P, nothing, T, n)

peng_robinson("Methane", P, nothing, T, n)
