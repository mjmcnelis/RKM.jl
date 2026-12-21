using Revise, RKM
import DoubleFloats: Double64
import DataStructures: OrderedDict
import Plots: plotly
plotly()
include("$RKM_root/test/efficiency/efficiency_curve.jl")
!(@isdefined dy_dt!) ? include("$RKM_root/validation/ode/logistic/equations.jl") : nothing

precision = Float64
# precision = Double64
# precision = BigFloat

p = [0.5]

t0 = 1.0 |> precision
# t0 = -10.0 |> precision
y0 = [exp(t0)/(1.0 + exp(t0)) - p[1]]
tf = 10.0
dt0 = 1e-4

dict = OrderedDict(
    Doubling() => [BackwardEuler1(),
                   MagnusGenerator(; order = 1, time_symmetric = false),
                   ImplicitTrapezoid2(),
                   MagnusAugmented(; order = 2),
                   MagnusGenerator(; order = 1, time_symmetric = true),
                   Ralston3(),
                   RungeKutta4(),
                ],
    Embedded() => [TrapezoidRuleBDF2(),
                  #  BogackiShampine3(),
                  #  DormandPrince5(),
                  # TODO: Tsitouras5 is broken
                  #  DormandPrince8(),
                  #  Feagin10(),
                ],
)
epsilon_vect = 10.0.^LinRange(-4, -28, 25)
# epsilon_vect = [i * 10.0^p for p in -3:-1 for i in 1:9]
# farthest I got with Feagin14
# epsilon_vect = 10.0.^LinRange(-4, -80, 77)

@time plt = efficiency_curve(y0, y_exact, dy_dt!; precision, dict,
                             epsilon_vect, t0, tf, dt0, p)

display(plt)

println("\ndone")
