using DataFrames
using CSV
using GLMakie
import CairoMakie        # only used to save figures as vector PDFs
GLMakie.activate!()      # loading CairoMakie makes it the active backend, so switch back

# Every file you drop gets stored here: file name => its data table.
# After dropping, you can use it in the REPL, e.g.  datasets["R_1mA(5).txt"]
datasets = Dict{String,DataFrame}()

# The harmonic analysis of every time-domain file, as a table per file,
# e.g.  harmonics["Blue_diode_0.6 V 30 mV(40).txt"]
harmonics = Dict{String,DataFrame}()
n_harmonics = 5          # analyse up to 5f

# Mains pickup to remove from the residual: 50 Hz and its multiples up to mains_max
mains_frequency = 50.0   # Hz
mains_max = 1000.0       # Hz

# The file currently on screen, one of each kind (nothing = none dropped yet).
# A Ref is a box holding one value; current_time[] reads or changes what's inside.
current_time = Ref{Any}(nothing)
current_eis  = Ref{Any}(nothing)

# Name of the last dropped file, used to name saved figures
last_file = Ref("figure")

# Poster colours (hex codes), used by all the plots
blue     = "#0072B2"     # the data (Makie's default blue)
burgundy = "#800020"     # the highlighted point

# Tick labels without useless zeros: 1.50×10⁶ -> 1.5×10⁶, 10.0 -> 10
# so the labels don't overlap on narrow axes
function short_ticks(values)
    labels = map(values) do v
        if v == 0
            return "0"
        end
        e = floor(Int, log10(abs(v)))           # power of ten of this number
        if -3 <= e <= 4                          # normal-sized numbers: no ×10ⁿ
            s = string(round(v, sigdigits=6))
            return endswith(s, ".0") ? s[1:end-2] : s
        end
        m = string(round(v / 10.0^e, sigdigits=6))
        m = endswith(m, ".0") ? m[1:end-2] : m
        return m * "×10" * Makie.UnicodeFun.to_superscript(string(e))
    end
    return replace.(labels, "-" => "−")         # proper minus sign, like Makie's own labels
end

# Tick positions for log axes, instead of Makie's 10^2.5-style ticks:
#  - 3 decades or more: one tick per power of ten
#  - 1 to 3 decades:    1, 2, 5 × 10ⁿ
#  - under a decade:    ordinary round numbers (8.5, 9, 9.5 ...)
function log_tick_values(vmin, vmax)
    decades=log10(vmax/vmin)
    if decades >= 3
        return [10.0^e for e in ceil(Int, log10(vmin)):floor(Int, log10(vmax))]
    elseif decades >= 1
        values=[m*10.0^e for e in floor(Int, log10(vmin)):ceil(Int, log10(vmax)) for m in (1,2,5)]
        return filter(v -> vmin <= v <= vmax, values)
    else
        return Makie.get_tickvalues(WilkinsonTicks(5, k_min=3), vmin, vmax)
    end
end

# Tick labels for a wide log axis (only powers of ten): 10ⁿ
power_of_ten_labels(values) = ["10" * Makie.UnicodeFun.to_superscript(string(round(Int, log10(v)))) for v in values]

# Both together, to pass as  xticks=log_ticks  /  yticks=log_ticks  on a log axis
function log_ticks(vmin, vmax)
    values=log_tick_values(vmin, vmax)
    if log10(vmax/vmin) >= 3
        return (values, power_of_ten_labels(values))
    else
        return (values, short_ticks(values))      # e.g. 8.5, 9, 9.5, 10 or 2×10⁻⁴
    end
end

# Least-squares fit of the theoretical sine at the known frequency:
#     y(t) = A sin(2πft) + B cos(2πft) + C
# This equals amplitude·sin(2πft + phase) + offset, but written this way the
# fit is linear in A, B, C, so it has an exact solution (no starting guesses).
function fit_sine(Time, y, Frequency)
    ω=2π*Frequency
    M=[sin.(ω .* Time) cos.(ω .* Time) ones(length(Time))]   # one column per term
    A, B, C = M \ y                     # \ solves it in the least-squares sense
    fit=A .* sin.(ω .* Time) .+ B .* cos.(ω .* Time) .+ C
    amplitude=hypot(A, B)               # sqrt(A² + B²)
    phase=atan(B, A)                    # in radians
    return fit, amplitude, phase, C
end

# Same idea as fit_sine, but with all harmonics at once:
#     y(t) = C + Σₖ [Aₖ sin(2πkft) + Bₖ cos(2πkft)],   k = 1..n
# Returns the amplitude and phase of each harmonic (Fourier coefficients at
# exactly k·f), and the noise level of those amplitudes: if the residual noise
# has rms σ, a fitted sin or cos coefficient scatters by σ·√(2/N) (white noise).
function fit_harmonics(Time, y, Frequency, n)
    ω=2π*Frequency
    columns=[ones(length(Time))]
    for k in 1:n
        push!(columns, sin.(k*ω .* Time))
        push!(columns, cos.(k*ω .* Time))
    end
    M=hcat(columns...)                  # one column per term
    p=M \ y
    A=p[2:2:end]                        # the sin coefficients, k = 1..n
    B=p[3:2:end]                        # the cos coefficients
    amplitudes=hypot.(A, B)
    phases=atan.(B, A)                  # in radians
    σ=rms(y .- M*p)                     # noise left after removing all harmonics
    amplitude_noise=σ*sqrt(2/length(y))
    return amplitudes, phases, amplitude_noise
end

# Harmonics smaller than this are indistinguishable from noise (3σ criterion)
noise_sigmas = 3

# Bar chart of harmonic amplitudes on a log axis, with the noise level as a
# dashed line; bars below it are drawn faded (they're noise, not signal).
# (Bars start a bit below the smallest one, since a log axis has no zero.)
function harmonic_bars!(ax, k, amplitudes, noise_level)
    real=amplitudes .> noise_level
    colors=[r ? (blue, 1.0) : (blue, 0.3) for r in real]
    bottom=min(minimum(amplitudes), noise_level)/3
    barplot!(ax, k, amplitudes, fillto=bottom, color=colors)
    noise_line!(ax, noise_level, last(k), :right)     # label on the right, away from the tall 1st bar
end

# Dashed horizontal line marking the noise level, labelled at x = x_label
# (side = :left: text starts there, :right: text ends there)
function noise_line!(ax, level, x_label, side=:left; color=:gray, label="noise")
    hlines!(ax, level, color=color, linestyle=:dash)
    text!(ax, x_label, level, text="$(label) ($(noise_sigmas)σ)", color=color, fontsize=12,
          align=(side,:bottom), offset=(side == :left ? 4 : -4, 2))
end

# Points with a line through them; points flagged as noise are drawn hollow
function points_with_noise!(ax, k, values, is_real, color)
    lines!(ax, k, values, color=color)
    scatter!(ax, k, values, color=[r ? color : :white for r in is_real],
             strokecolor=color, strokewidth=1.5, markersize=11)
end

# Harmonic analysis of one time-domain file: fills the second window and
# prints/stores the table. Current must be in A here, so V₁/Iₖ comes out in Ω.
function draw_harmonics!(H, Time, Potential, Current, Frequency, file_name)

    amp_V, _, noise_amp_V = fit_harmonics(Time, Potential, Frequency, n_harmonics)
    amp_I, phase_I, noise_amp_I = fit_harmonics(Time, Current, Frequency, n_harmonics)
    k=1:n_harmonics

    # noise levels (3σ) and which harmonics stand above them
    noise_V=noise_sigmas*noise_amp_V
    noise_I=noise_sigmas*noise_amp_I
    real_V=amp_V .> noise_V
    real_I=amp_I .> noise_I

    # phase of each harmonic relative to the fundamental (φₖ − k·φ₁), in -180..180°
    rel_phase_I=rad2deg.(rem2pi.(phase_I .- k .* phase_I[1], RoundNearest))

    table=DataFrame(
        "k"                 => collect(k),
        "Frequency (Hz)"    => k .* Frequency,
        "Vk/V1"             => amp_V ./ amp_V[1],
        "Ik (A)"            => amp_I,
        "Ik/I1"             => amp_I ./ amp_I[1],
        "phase Ik - k*phase I1 (°)" => rel_phase_I,
        "V1/Ik (Ω)"         => amp_V[1] ./ amp_I,
        "Ik above noise"    => real_I)
    harmonics[file_name]=table
    println("Harmonics of $(file_name):")
    display(table)
    println("Noise level ($(noise_sigmas)σ): V $(noise_V) V, I $(noise_I) A")

    # amplitude of each harmonic
    empty!(H.Amplitudes_V)
    empty!(H.Amplitudes_I)
    harmonic_bars!(H.Amplitudes_V, k, amp_V, noise_V)
    harmonic_bars!(H.Amplitudes_I, k, amp_I .* 1e6, noise_I * 1e6)      # A -> µA for the plot

    # harmonic ratios: each signal has its own noise level (current blue, potential
    # burgundy, labels on opposite sides so they don't overlap);
    # hollow points are below their own noise level
    empty!(H.Ratios)
    empty!(H.Harmonic_Z)
    points_with_noise!(H.Ratios, k[2:end], amp_I[2:end] ./ amp_I[1], real_I[2:end], blue)
    points_with_noise!(H.Ratios, k[2:end], amp_V[2:end] ./ amp_V[1], real_V[2:end], burgundy)
    noise_line!(H.Ratios, noise_I / amp_I[1], 2, :left, color=blue, label="I noise")
    noise_line!(H.Ratios, noise_V / amp_V[1], n_harmonics, :right, color=burgundy, label="V noise")

    # harmonic impedance: a current at the noise level gives the biggest V₁/Iₖ
    # we can measure, so values above the line are noise, not the device
    points_with_noise!(H.Harmonic_Z, k, amp_V[1] ./ amp_I, real_I, blue)
    noise_line!(H.Harmonic_Z, amp_V[1] / noise_I, 1)

    for ax in (H.Amplitudes_V, H.Amplitudes_I, H.Ratios, H.Harmonic_Z)
        autolimits!(ax)
    end
    H.status[]="Harmonics of $(file_name)   (f = $(Frequency) Hz)"
end

# Root mean square, e.g. of the residual
rms(x) = sqrt(sum(abs2, x) / length(x))

# The mains lines (50, 100, 150 ... Hz) that this measurement can actually resolve:
#  - at least one full mains period must be recorded (otherwise it looks like an offset)
#  - below half the sampling rate (otherwise it can't be seen at all)
#  - not on top of one of our signal harmonics k·f (can't tell them apart);
#    the frequency resolution is 1/T, and fitting both together still separates
#    them down to about half of that
function mains_frequencies(Time, Frequency)
    T=Time[end]-Time[1]                     # length of the recording
    fs=(length(Time)-1)/T                   # sampling rate
    candidates=mains_frequency:mains_frequency:mains_max
    resolvable=filter(candidates) do m
        m > 1/T && m < fs/2 && all(abs(m - k*Frequency) > 0.5/T for k in 1:n_harmonics)
    end
    return collect(resolvable)
end

# Removes sines at the given frequencies (and the offset) by least squares,
# returns what's left. Same trick as fit_sine, just with more frequencies.
function remove_sines(Time, y, freqs)
    columns=[ones(length(Time))]
    for f in freqs
        push!(columns, sin.(2π*f .* Time))
        push!(columns, cos.(2π*f .* Time))
    end
    M=hcat(columns...)
    return y .- M*(M \ y)
end

# A number written short for titles, e.g. 3.21×10⁻⁵
short_number(x) = short_ticks([round(x, sigdigits=3)])[1]

# Reads one measurement file and draws it on the two axes
# (H holds the axes of the harmonics window, see drop_window)
function load_file!(f, Axis_Potential, Axis_Current, Axis_Res_Potential, Axis_Res_Current,
                    Axis_Nyquist, Axis_Phase, Axis_Module, status, H)

    file_name=basename(f)
    if startswith(file_name, ".")       # skips hidden files like .DS_Store
        return
    end

    df=CSV.read(f,DataFrame)
    Frequency=df."Frequency (Hz)"[1]
    Current=df."Current (AC) (A)" .* 1e6       # A -> µA (the data in datasets stays in A)
    Potential=df."Potential (AC) (V)"
    Time=df."Time domain (s)"

    datasets[file_name]=df
    last_file[]=file_name
    current_time[]=df

    # fit the theoretical sine; the residual is what's left (noise + harmonics)
    fit_V, amp_V, phase_V, offset_V = fit_sine(Time, Potential, Frequency)
    fit_I, amp_I, phase_I, offset_I = fit_sine(Time, Current, Frequency)
    Residual_V=Potential .- fit_V
    Residual_I=Current .- fit_I

    # the same residual, but with the mains pickup (50 Hz and multiples) also removed
    mains=mains_frequencies(Time, Frequency)
    Residual_V_nomains=remove_sines(Time, Potential, vcat(Frequency, mains))
    Residual_I_nomains=remove_sines(Time, Current, vcat(Frequency, mains))

    # clear the previous plot and draw the new file
    empty!(Axis_Potential)
    empty!(Axis_Current)
    empty!(Axis_Res_Potential)
    empty!(Axis_Res_Current)
    lines!(Axis_Potential, Time, Potential, color=blue)
    lines!(Axis_Current, Time, Current, color=blue)
    lines!(Axis_Potential, Time, fit_V, color=burgundy, linestyle=:dash)    # the fit on top
    lines!(Axis_Current, Time, fit_I, color=burgundy, linestyle=:dash)
    # residual with mains in grey, without mains in blue on top
    lines!(Axis_Res_Potential, Time, Residual_V, color=(:gray, 0.6))
    lines!(Axis_Res_Current, Time, Residual_I, color=(:gray, 0.6))
    lines!(Axis_Res_Potential, Time, Residual_V_nomains, color=blue)
    lines!(Axis_Res_Current, Time, Residual_I_nomains, color=blue)
    Axis_Potential.title = "Potential_$(Frequency) Hz"
    Axis_Current.title = "Current_$(Frequency) Hz"
    if isempty(mains)
        Axis_Res_Potential.title = "Residual rms = $(short_number(rms(Residual_V))) V (mains not resolvable)"
        Axis_Res_Current.title = "Residual rms = $(short_number(rms(Residual_I))) µA (mains not resolvable)"
    else
        Axis_Res_Potential.title = "Residual rms = $(short_number(rms(Residual_V))) → $(short_number(rms(Residual_V_nomains))) V"
        Axis_Res_Current.title = "Residual rms = $(short_number(rms(Residual_I))) → $(short_number(rms(Residual_I_nomains))) µA"
    end
    autolimits!(Axis_Potential)
    autolimits!(Axis_Current)
    autolimits!(Axis_Res_Potential)
    autolimits!(Axis_Res_Current)

    println("Fit V: amplitude = $(amp_V) V, phase = $(rad2deg(phase_V))°, offset = $(offset_V) V")
    println("Fit I: amplitude = $(amp_I) µA, phase = $(rad2deg(phase_I))°, offset = $(offset_I) µA")
    println("Residual rms / amplitude: V $(rms(Residual_V)/amp_V), I $(rms(Residual_I)/amp_I)")
    if isempty(mains)
        println("Mains: no mains line can be resolved in this measurement")
    else
        println("Mains removed at $(Int.(mains)) Hz")
        println("Residual rms without mains: V $(rms(Residual_V_nomains)) V ($(round(Int, 100*(1-rms(Residual_V_nomains)/rms(Residual_V))))% less), I $(rms(Residual_I_nomains)) µA ($(round(Int, 100*(1-rms(Residual_I_nomains)/rms(Residual_I))))% less)")
    end

    draw_EIS!(Axis_Nyquist, Axis_Phase, Axis_Module)     # moves the highlighted points to this frequency

    # the second window: current in A here, so V₁/Iₖ comes out in Ω
    draw_harmonics!(H, Time, Potential, df."Current (AC) (A)", Frequency, file_name)

    status[] = "Loaded: $(file_name)   ($(nrow(df)) points, $(Frequency) Hz)"
    println("Loaded $(file_name)")
    display(first(df,5))
end

function load_file_EIS!(f,Axis_Nyquist,Axis_Phase, Axis_Module, status)

    file_name=basename(f)
    if startswith(file_name, ".")       
        return
    end

    df=CSV.read(f,DataFrame)
    datasets[file_name]=df
    if current_time[] === nothing       # figures are named after the time-domain file if there is one
        last_file[]=file_name
    end
    current_eis[]=df

    draw_EIS!(Axis_Nyquist, Axis_Phase, Axis_Module)

    status[] = "Loaded: $(file_name)   ($(nrow(df)) points)"
    println("Loaded $(file_name)")

end

# 244290 -> "244.3 kHz", 463.49 -> "463.5 Hz"
function frequency_text(f)
    if f >= 1000
        return "$(round(f/1000, sigdigits=4)) kHz"
    else
        return "$(round(f, sigdigits=4)) Hz"
    end
end

# Writes text beside a point; on the left of it if the point is in the right
# half of the plot (on_right = true), so the text doesn't run off the edge
function label_next_to!(ax, x, y, label, on_right)
    if on_right
        text!(ax, x, y, text=label, align=(:right,:bottom), offset=(-10,6), color=burgundy, fontsize=14)
    else
        text!(ax, x, y, text=label, align=(:left,:bottom), offset=(10,6), color=burgundy, fontsize=14)
    end
end

# Redraws the whole EIS row from current_eis, and puts burgundy points at the
# frequency of the time-domain file in current_time (if one is loaded).
# Both load functions call this, so it works whichever file is dropped first.
function draw_EIS!(Axis_Nyquist, Axis_Phase, Axis_Module)

    if current_eis[] === nothing       # no EIS file dropped yet, nothing to draw
        return
    end

    df=current_eis[]
    #idx_EIS=df."-Z'' (Ω)" .>0
    Zre=df."Z' (Ω)"
    Zimg=df."-Z'' (Ω)"
    Frequency=df."Frequency (Hz)"
    Z=df."Z (Ω)"
    Phase=df."-Phase (°)"

    empty!(Axis_Nyquist)
    empty!(Axis_Phase)
    empty!(Axis_Module)
    # hovering over a point shows its frequency
    scatter!(Axis_Nyquist,Zre, Zimg, color=blue,
        inspector_label=(plot,i,pos)->"f = $(Frequency[i]) Hz\nZ' = $(round(pos[1],sigdigits=4)) Ω\n-Z'' = $(round(pos[2],sigdigits=4)) Ω")
    lines!(Axis_Phase,Frequency, Phase, color=blue)
    lines!(Axis_Module,Frequency, Z, color=blue)

    if current_time[] !== nothing      # a time-domain file is loaded too
        Frequency_t=current_time[]."Frequency (Hz)"[1]
        i=argmin(abs.(Frequency .- Frequency_t))     # row with the closest EIS frequency
        # the dot: burgundy with a black outline
        # ([ ] makes a one-point list, since scatter! expects lists)
        dot=(color=burgundy, markersize=15, strokecolor=:black, strokewidth=1.5)
        scatter!(Axis_Nyquist, [Zre[i]], [Zimg[i]]; dot...,
            inspector_label=(plot,j,pos)->"f = $(Frequency[i]) Hz\nZ' = $(round(pos[1],sigdigits=4)) Ω\n-Z'' = $(round(pos[2],sigdigits=4)) Ω")
        scatter!(Axis_Phase, [Frequency[i]], [Phase[i]]; dot...)
        scatter!(Axis_Module, [Frequency[i]], [Z[i]]; dot...)

        # the frequency written next to the dot
        f_label=frequency_text(Frequency[i])
        label_next_to!(Axis_Nyquist, Zre[i], Zimg[i], f_label, Zre[i] > (minimum(Zre)+maximum(Zre))/2)
        on_right=log10(Frequency[i]) > (log10(minimum(Frequency))+log10(maximum(Frequency)))/2
        label_next_to!(Axis_Phase, Frequency[i], Phase[i], f_label, on_right)
        label_next_to!(Axis_Module, Frequency[i], Z[i], f_label, on_right)
    end

    Axis_Nyquist.title="Nyquist"
    Axis_Phase.title="Bode_Phase Difference"
    Axis_Module.title="Bode_Modulus"
    autolimits!(Axis_Nyquist)
    autolimits!(Axis_Phase)
    autolimits!(Axis_Module)

end

# Runs f() (e.g. saving) with every axis of fig pinned to what's on screen.
# Makie resets axes to their automatic limits when saving, which would throw
# away your zoom; afterwards the window gets its zoom back, and Ctrl+click
# still resets to the full view.
function with_current_view(f, fig)
    axes=[c for c in fig.content if c isa Axis]
    views=[ax.finallimits[] for ax in axes]      # what's on screen right now
    old=[ax.limits[] for ax in axes]
    for (ax, v) in zip(axes, views)
        lo=v.origin
        hi=v.origin .+ v.widths
        ax.limits[]=((lo[1], hi[1]), (lo[2], hi[2]))
    end
    try
        f()
    finally                                      # restore, even if saving failed
        for (ax, o, v) in zip(axes, old, views)
            ax.limits[]=o
            ax.targetlimits[]=v
        end
    end
end

# Saves both windows into a "Figures" folder next to this script, named after
# the last dropped file: PNG at 3× resolution (slides) and PDF (vector graphics,
# stays sharp at any size, for the poster). Zoomed views are saved as zoomed.
function save_figures(Fig, Fig_H, status)
    folder=joinpath(@__DIR__, "Figures")
    mkpath(folder)                              # creates the folder if it isn't there
    name=replace(last_file[], r"\.txt$" => "")  # file name without .txt (only that, other dots stay)
    for (fig, kind) in ((Fig, "main"), (Fig_H, "harmonics"))
        base=joinpath(folder, "$(name) - $(kind)")
        with_current_view(fig) do
            save(base * ".png", fig, px_per_unit=3)
            save(base * ".pdf", fig, backend=CairoMakie)
        end
    end
    status[]="Saved: Figures/$(name) - main / harmonics (.png and .pdf)"
    println("Saved figures to $(folder)")
end


function drop_window()

    Fig=Figure(size=(1100,1050))

    top    = GridLayout(Fig[1, 1:2])   # row for time domain
    bottom = GridLayout(Fig[2, 1:2])   # row for frequency domain

    # the text line at the top; status[] = "..." changes what it says
    status=Observable("Drag a measurement file into this window   (press S to save the figures)")
    Label(Fig[0,1:2], status, fontsize=18)

    Axis_Potential=Axis(top[1,1],title = "Potential",xlabel="Time (s)",
    ylabel="Potential (V)")
    Axis_Current=Axis(top[1,2],title = "Current",xlabel="Time (s)",
    ylabel="Current (µA)")

    # residuals, under the data they belong to
    Axis_Res_Potential=Axis(top[2,1],title = "Residual",xlabel="Time (s)",
    ylabel="Residual (V)", ytickformat=short_ticks)
    Axis_Res_Current=Axis(top[2,2],title = "Residual",xlabel="Time (s)",
    ylabel="Residual (µA)", ytickformat=short_ticks)
    # zooming in time on the data zooms the residual with it, and the other way round
    linkxaxes!(Axis_Potential, Axis_Res_Potential)
    linkxaxes!(Axis_Current, Axis_Res_Current)
    # one legend for both residual plots, underneath them
    Legend(top[3,1:2], [LineElement(color=(:gray, 0.6)), LineElement(color=blue)],
        ["residual", "residual, mains (50 Hz + multiples) removed"],
        orientation=:horizontal, framevisible=false)

    # yautolimitmargin=(bottom, top): 15% empty space above the data, so the
    # frequency label next to the dot doesn't touch the top edge
    Axis_Nyquist=Axis(bottom[1,1],title="Nyquist",
        xlabel="Z' (Ω)", ylabel="-Z'' (Ω)",
        xtickformat=short_ticks, ytickformat=short_ticks, yautolimitmargin=(0.05, 0.15))

    Axis_Phase=Axis(bottom[1,2],title="Phase difference",
        xlabel="Frequency (Hz)",ylabel="Phase difference (deg)",xscale=log10, xticks=log_ticks,
        yautolimitmargin=(0.05, 0.15))

    Axis_Module=Axis(bottom[1,3],title="Modulus",
        xlabel="Frequency (Hz)",ylabel="|Z| (Ω)",xscale=log10, yscale=log10,
        xticks=log_ticks, yticks=log_ticks, yautolimitmargin=(0.05, 0.15))

    # ---- the second window: harmonic analysis ----
    Fig_H=Figure(size=(1000,750))
    status_H=Observable("Drop a time-domain file to see its harmonics")
    Label(Fig_H[0,1:2], status_H, fontsize=18)

    Amplitudes_V=Axis(Fig_H[1,1], title="Potential harmonics", xlabel="Harmonic k",
        ylabel="Amplitude Vₖ (V)", yscale=log10, yticks=log_ticks, xticks=1:n_harmonics)
    Amplitudes_I=Axis(Fig_H[1,2], title="Current harmonics", xlabel="Harmonic k",
        ylabel="Amplitude Iₖ (µA)", yscale=log10, yticks=log_ticks, xticks=1:n_harmonics)
    Ratios=Axis(Fig_H[2,1], title="Harmonic ratios", xlabel="Harmonic k",
        ylabel="Amplitude ratio to fundamental", yscale=log10, yticks=log_ticks, xticks=2:n_harmonics,
        yautolimitmargin=(0.05, 0.12))
    Harmonic_Z=Axis(Fig_H[2,2], title="Harmonic impedance V₁/Iₖ", xlabel="Harmonic k",
        ylabel="V₁/Iₖ (Ω)", yscale=log10, yticks=log_ticks, xticks=1:n_harmonics,
        yautolimitmargin=(0.05, 0.12))
    # legend made once here (colours match draw_harmonics!)
    axislegend(Ratios, [MarkerElement(color=blue, marker=:circle), MarkerElement(color=burgundy, marker=:circle)],
        ["Iₖ/I₁", "Vₖ/V₁"], position=:rt)

    # all the harmonics-window pieces in one bundle, so we pass one thing instead of five
    H=(Amplitudes_V=Amplitudes_V, Amplitudes_I=Amplitudes_I, Ratios=Ratios, Harmonic_Z=Harmonic_Z, status=status_H)

    # this runs every time files are dropped on either window
    function handle_drop(files)
        for f in files
            try
                df=CSV.read(f,DataFrame)
                if "Z' (Ω)" in names(df)
                    load_file_EIS!(f,Axis_Nyquist,Axis_Phase, Axis_Module, status)
                else
                    load_file!(f, Axis_Potential, Axis_Current, Axis_Res_Potential, Axis_Res_Current,
                               Axis_Nyquist, Axis_Phase, Axis_Module, status, H)
                end
            catch err
                status[] = "Could not read $(basename(f)) (see REPL)"
                @warn "Could not read $(f)" exception=err
            end
        end
    end
    on(handle_drop, events(Fig).dropped_files)
    on(handle_drop, events(Fig_H).dropped_files)

    # pressing S in either window saves both figures
    for F in (Fig, Fig_H)
        on(events(F).keyboardbutton) do event
            if event.action == Keyboard.press && event.key == Keyboard.s
                save_figures(Fig, Fig_H, status)
            end
        end
    end

    DataInspector(Fig)
    DataInspector(Fig_H)
    display(Fig)
    display(GLMakie.Screen(), Fig_H)     # GLMakie.Screen() = a new, separate window

    return Fig, Fig_H
end

drop_window()
