using Polynomials
using CairoMakie
using CoolProp
using Unitful
using Printf
using DataFrames

#=
This code is to calculate the properties of gases using the Ideal Gas Law, Van der Waals EoS,
Soave-Redlich-Kwong EoS. and Peng-Robinson EoS.

=#

# Ideal Gas Law

const R = 8314.462u"L * Pa / (mol * K)" # L Pa / (mol K)

function ideal_gas(P, V, T, n::Float64=1.0)
    @printf("\e[1mIdeal Gas Law: \e[0m \n")
    n = n * u"mol" # mol

    if P === nothing # Solve for P if unknown
        P = (n * R * T / V)
    elseif V === nothing # Solve for V if unknown
        V = n * R * T / P |> u"L"
    end

    # Print ideal gas properties
    @printf("\nPressure (P): %.3f \nVolume (V): %.3f \nTemperature (T): %.3f \nMoles (n): %.3f \n", P |> u"MPa", V |> u"L", T, n)

    # Calculate compressibility factor Z
    Z = (P * V) / (n * R * T)
    @printf("\nCompressibility Factor (Z): %.3f\n", Z)

    # returns compressibility factor Z as result
    return Z
end

function van_der_waals(gas::AbstractString, P, V, T, n::Float64=1.0)
    # get and show gas properties for van der waals
    println("\n\e[1mVan der Waals Equation Properties for $gas: \e[0m \n")
    Tc = PropsSI("Tcrit", gas) * u"K" # K
    Pc = PropsSI("Pcrit", gas) * u"Pa" # Pa
    n = n * u"mol" # mol

    # calculate correction factors
    a = 27 / 64 * (R^2 * Tc^2) / Pc # pressure correction
    b = R * Tc / (8 * Pc) # volume correction

    @printf("Critical Temperature (Tc): %.3f \nCritical Pressure (Pc): %.3f \na = %.3f \nb = %.3f \n", Tc, Pc |> u"MPa", a, b)

    if P === nothing # solve for P if unknown
        P = (n * R * T) / (V - n * b) - (a * n^2) / V^2
    elseif V === nothing # solve for V if unknown
        # calculate array of cubic polynomial coefficients in descending power order
        coeffs = [
            ustrip(P),
            ustrip(- (P * b + R * T)),
            ustrip(a),
            ustrip(- a * b)
            ]

        println("\nPolynomial Coefficients: ", coeffs)

        # calculate cubic polynomial root
        p = Polynomial(reverse(coeffs))
        r = roots(p)
        println("\nPolynomial Roots: ", r)

        # isolate real root that is larger than volume correction factor b
        Vm = [real(z) for z in r if abs(imag(z)) < 1e-12 && real(z) > ustrip(b)] * u"L / mol"
        @printf("Molar Volume (Vm): %.3f \n", Vm[1])
        V = Vm[1] * n
    end

    # show gas properties w.r.t van der waals
    @printf("\nPressure (P): %.3f \nVolume (V): %.3f \nTemperature (T): %.3f \nMoles (n): %.3f \n", P |> u"MPa", V, T, n)

    # calculate compressibility factor Z and return as result
    Z = (P * V) / (n * R * T)
    @printf("\nCompressibility Factor (Z): %.3f\n", Z)

    return Z
end

function soave_readlich_kwong(gas::AbstractString, P, V, T, n::Float64=1.0)
    # get and show critical gas properties for SRK
    println("\n\e[1mSoave-Redlich-Kwong Equation Properties for $gas: \e[0m \n")
    Tc = PropsSI("Tcrit", gas) * u"K" # K
    Pc = PropsSI("Pcrit", gas) * u"Pa" # Pa
    ω = PropsSI("acentric", gas)
    n = n * u"mol" # mol

    # Calculate correction factors
    Tr = T / Tc
    α = (1 + (0.48508 + 1.55171 * ω - 0.15613 * ω^2) * (1 - sqrt(Tr)))^2 # attraction factor 
    a = 0.427480 * (R ^ 2 * Tc^2) / (Pc) # pressure correction
    b = 0.086640 * (R * Tc) / (Pc) # volume correction

    @printf("\nCritical Temperature (Tc): %.3f \nCritical Pressure (Pc): %.3f \na = %.3f \nb = %.3f \nα = %.3f \n", Tc, Pc |> u"MPa", a, b, α)

    if P === nothing # solve for P if unknown
        Vm = V / n
        P = (R * T) / (Vm - b) - (a * α / (Vm * (Vm + b)))
    elseif V === nothing # solve for V if unknown
        # define cubic polynomial terms in descending power order
        coeffs = [
            ustrip(P),
            ustrip(- R * T),
            ustrip(- (P * b^2 + R * T * b - a * α)),
            ustrip(- a * b * α)
        ]
        
        # calculate polynomial roots
        println("\nPolynomial Coefficients: ", coeffs)
        p = Polynomial(reverse(coeffs))
        r = roots(p)
        println("\nPolynomial Roots: ", r)

        # isolate real root that is larger than volume correction factor b
        Vm = [real(z) for z in r if abs(imag(z)) < 1e-12 && real(z) > ustrip(b)] * u"L / mol"
        @printf("Molar Volume (Vm): %.3f \n", Vm[1])
        V = Vm[1] * n
    end

    # show gas properties w.r.t SRK EoS
    @printf("\nPressure (P): %.3f \nVolume (V): %.3f \nTemperature (T): %.3f \nMoles (n): %.3f \n", P |> u"MPa", V, T, n)

    # calculate compressibility factor Z and return as result
    Z = (P * V) / (n * R * T)
    @printf("\nCompressibility Factor (Z): %.3f\n", Z)

    return Z
end

function peng_robinson(gas::AbstractString, P, V, T, n::Float64=1.0)
    # get and show gas properties for PR
    println("\n\e[1mPeng-Robinson Equation Properties for $gas: \e[0m \n")
    Tc = PropsSI("Tcrit", gas) * u"K" # K
    Pc = PropsSI("Pcrit", gas) * u"Pa" # Pa
    ω = PropsSI("acentric", gas)
    n = n * u"mol" # mol

    # calculate correction factors
    Tr = T / Tc
    α = (1 + (0.37464 + 1.54226 * ω - 0.26992 * ω^2) * (1 - sqrt(Tr)))^2 # attraction factor
    a = 0.45724 * (R^2 * Tc^2) / (Pc) # pressure correction
    b = 0.07780 * (R * Tc) / (Pc) # volume correction

    @printf("\nCritical Temperature (Tc): %.3f \nCritical Pressure (Pc): %.3f \na = %.3f \nb = %.3f \nα = %.3f \n", Tc, Pc |> u"MPa", a, b, α)

    if P === nothing # solve for P if unknown
        Vm = V / n
        P = (R * T) / (Vm - b) - (a * α / (Vm^2 + 2 * b * Vm - b^2))
    elseif V === nothing # solve for V if unknown
        # define cubic polynomial roots in descending power order
        coeffs = [
            ustrip(P),
            ustrip(P * b - R * T),
            ustrip(a * α - 3 * P * b^2 - 2 * R * T * b),
            ustrip(P * b^3 - a * α * b + R * T *b^2)
        ]

        # solve for polynomial roots
        println("\nPolynomial Coefficients: ", coeffs)
        p = Polynomial(reverse(coeffs))
        r = roots(p)
        println("\nPolynomial Roots: ", r)

        # isolate real root larger than volume correction factor b
        Vm = [real(z) for z in r if abs(imag(z)) < 1e-12 && real(z) > ustrip(b)] * u"L / mol"
        @printf("Molar Volume (Vm): %.3f \n", Vm[1])
        V = Vm[1] * n
    end

    # show gas properties w.r.t PR EoS
    @printf("\nPressure (P): %.3f \nVolume (V): %.3f \nTemperature (T): %.3f \nMoles (n): %.3f \n", P |> u"MPa", V, T, n)

    # calculate compressibility factor Z and return as result
    Z = (P * V) / (n * R * T)
    @printf("\nCompressibility Factor (Z): %.3f\n", Z)
    return Z
end

function virial(gas::AbstractString, P, V, T, n::Float64=1.0)
    println("\n\e[1mVirial Equation Properties for $gas: \e[0m \n")
    n = n * u"mol" # mol

    if P === nothing # solve for P if unknown
        # get virial coefficients via temperature and molar density
        Dm = n / V |> u"mol / m^3"
        B_virial = PropsSI("BVIRIAL", "T", ustrip(T), "Dmolar", ustrip(Dm), gas) * u"m^3 / mol" |> u"L / mol"
        C_virial = PropsSI("CVIRIAL", "T", ustrip(T), "Dmolar", ustrip(Dm), gas) * u"m^6 / mol^2" |> u"L ^ 2 / mol^2"
        Vm = V / n
        P = (R * T) / Vm * (1 + B_virial/Vm + C_virial/Vm^2)
    elseif V === nothing # solve for V if unknown
        # get virial coefficients via temperature and pressure
        B = PropsSI("BVIRIAL", "T", ustrip(T), "P", ustrip(P), gas)
        C = PropsSI("CVIRIAL", "T", ustrip(T), "P", ustrip(P), gas)

        # define polynomial roots in descending power order
        coeffs = [
            ustrip(P / (R * T)),
            ustrip(-1),
            ustrip(- B),
            ustrip(- C)
        ]

        # solve for polynomial roots
        println("\nPolynomial Coefficients: ", coeffs)
        p = Polynomial(reverse(coeffs))
        r = roots(p)
        println("\nPolynomial Roots: ", r)

        # isolate real root larger than 0 
        Vm = [real(z) for z in r if abs(imag(z)) < 1e-12 && real(z) > ustrip(0)] * u"L / mol"
        @printf("Molar Volume (Vm): %.3f \n", Vm[1])
        V = Vm[1] * n
    end

    # show first and second virial coefficients
    @printf("Second Virial Coefficient (B): %.3f \nThird Virial Coefficient (C): %.3f \n", B_virial, C_virial)

    # show gas properties w.r.t virial EoS
    @printf("\nPressure (P): %.3f \nVolume (V): %.3f \nTemperature (T): %.3f \nMoles (n): %.3f \n", P |> u"MPa", V, T, n)

    # calculate compressibility factor Z and return as result
    Z = (P * V) / (n * R * T)
    @printf("\nCompressibility Factor (Z): %.3f\n", Z)
    return Z
end

P = 5.0u"MPa" |> u"Pa"
#V = 1e-3u"m^3" |> u"L"
#V = 22.500u"L"
T = 400.0u"°C" |> u"K"
n = 20.0

gas = "Methane"

peng_robinson(gas, nothing, V, T, n)
virial(gas, nothing, V, T, n)

#T = [25.0, 50.0, 100.0, 200.0, 400.0, 800.0]

Zs_ideal = []
Zs_vdw = []
Zs_srk = []
Zs_pr = []
T_eval = []

for T in T

    T = T * u"°C" |> u"K"
    push!(T_eval, ustrip(T))

    println("------------------------------------------------")
    @printf("\e[1mT = %.3f \e[0m \n", T)

    Z_ideal = ideal_gas(nothing, V, T, n)
    push!(Zs_ideal, Z_ideal)

    Z_vdw = van_der_waals(gas, nothing, V, T, n)
    push!(Zs_vdw, Z_vdw)

    Z_srk = soave_readlich_kwong(gas, nothing, V, T, n)
    push!(Zs_srk, Z_srk)

    Z_pr = peng_robinson(gas, nothing, V, T, n)
    push!(Zs_pr, Z_pr)
end

df = DataFrame(
    Temperature = T_eval,
    Ideal = Zs_ideal,
    VDW = Zs_vdw,
    SRK = Zs_srk,
    PR = Zs_pr
)

println(df)

# 2. Structured plot with customization and saving
fig = Figure(size = (600, 400))
ax = Axis(fig[1, 1],
    xlabel = "Temperature [K]",
    ylabel = "Compressibility Factor (Z)",
    xticks = LinearTicks(8),
    yticks = LinearTicks(5),
    xtickformat = "{:.1f}",
    ytickformat = "{:.3f}",
    xminorticksvisible = true,
    yminorticksvisible = true,)

ms=15
lw=3

ylims!(ax, 0.95, 1.05)
xlims!(ax, 273.0, 1100.0)

scatterlines!(ax, df.Temperature, df.Ideal, marker = :circle, markersize = ms, linewidth=lw, label="Ideal Gas Law")
scatterlines!(ax, df.Temperature, df.VDW, marker = :rect, markersize = ms, linewidth=lw, label="Van der Waals")
scatterlines!(ax, df.Temperature, df.SRK, marker = :diamond, markersize = ms, linewidth=lw, label="Soave-Redlich-Kwong")
scatterlines!(ax, df.Temperature, df.PR, marker = :utriangle, markersize = ms, linewidth=lw, label="Peng-Robinson")
axislegend(ax, position = :rb, framevisible = true)

save("plots/compressibility_factor.svg", fig) # Also supports .svg and .pdf
fig