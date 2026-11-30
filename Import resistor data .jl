using DataFrames
using CSV
using GLMakie

# Every file you drop gets stored here: file name => its data table.
# After dropping, you can use it in the REPL, e.g.  datasets["R_1mA(5).txt"]
datasets = Dict{String,DataFrame}()

# The file currently on screen, one of each kind (nothing = none dropped yet).
# A Ref is a box holding one value; current_time[] reads or changes what's inside.
current_time = Ref{Any}(nothing)
current_eis  = Ref{Any}(nothing)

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

# Reads one measurement file and draws it on the two axes
function load_file!(f, Axis_Potential, Axis_Current, Axis_Nyquist, Axis_Phase, Axis_Module, status)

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
    current_time[]=df

    # clear the previous plot and draw the new file
    empty!(Axis_Potential)
    empty!(Axis_Current)
    lines!(Axis_Potential, Time, Potential, color=blue)
    lines!(Axis_Current, Time, Current, color=blue)
    Axis_Potential.title = "Potential_$(Frequency) Hz"
    Axis_Current.title = "Current_$(Frequency) Hz"
    autolimits!(Axis_Potential)
    autolimits!(Axis_Current)

    draw_EIS!(Axis_Nyquist, Axis_Phase, Axis_Module)     # moves the highlighted points to this frequency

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


function drop_window()

    Fig=Figure(size=(1100,800))

    top    = GridLayout(Fig[1, 1:2])   # row for time domain
    bottom = GridLayout(Fig[2, 1:2])   # row for frequency domain

    # the text line at the top; status[] = "..." changes what it says
    status=Observable("Drag a measurement file into this window")
    Label(Fig[0,1:2], status, fontsize=18)

    Axis_Potential=Axis(top[1,1],title = "Potential",xlabel="Time (s)",
    ylabel="Potential (V)")
    Axis_Current=Axis(top[1,2],title = "Current",xlabel="Time (s)",
    ylabel="Current (µA)")

    Axis_Nyquist=Axis(bottom[1,1],title="Nyquist",
        xlabel="Z' (Ω)", ylabel="-Z'' (Ω)",
        xtickformat=short_ticks, ytickformat=short_ticks)

    Axis_Phase=Axis(bottom[1,2],title="Phase difference",
        xlabel="Frequency (Hz)",ylabel="Phase difference (deg)",xscale=log10)

    Axis_Module=Axis(bottom[1,3],title="Modulus",
        xlabel="Frequency (Hz)",ylabel="|Z| (Ω)",xscale=log10, yscale=log10)

    # this runs every time files are dropped on the window
    on(events(Fig).dropped_files) do files
        for f in files
            try
                df=CSV.read(f,DataFrame)
                if "Z' (Ω)" in names(df) 
                    load_file_EIS!(f,Axis_Nyquist,Axis_Phase, Axis_Module, status)
                else 
                    load_file!(f, Axis_Potential, Axis_Current, Axis_Nyquist, Axis_Phase, Axis_Module, status)
                end
            catch err
                status[] = "Could not read $(basename(f)) (see REPL)"
                @warn "Could not read $(f)" exception=err
            end
        end
    end

    DataInspector(Fig)
    display(Fig)

    return Fig
end

drop_window()
