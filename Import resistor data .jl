using DataFrames
using CSV
using GLMakie

# Every file you drop gets stored here: file name => its data table.
# After dropping, you can use it in the REPL, e.g.  datasets["R_1mA(5).txt"]
datasets = Dict{String,DataFrame}()

# Reads one measurement file and draws it on the two axes
function load_file!(f, Axis_Potential, Axis_Current, status)

    file_name=basename(f)
    if startswith(file_name, ".")       # skips hidden files like .DS_Store
        return
    end

    df=CSV.read(f,DataFrame)
    Frequency=df."Frequency (Hz)"[1]
    Current=df."Current (AC) (A)"
    Potential=df."Potential (AC) (V)"
    Time=df."Time domain (s)"

    datasets[file_name]=df

    # clear the previous plot and draw the new file
    empty!(Axis_Potential)
    empty!(Axis_Current)
    lines!(Axis_Potential, Time, Potential)
    lines!(Axis_Current, Time, Current)
    Axis_Potential.title = "Potential_$(Frequency)"
    Axis_Current.title = "Current_$(Frequency)"
    autolimits!(Axis_Potential)
    autolimits!(Axis_Current)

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
    #idx_EIS=df."-Z'' (Ω)" .>0
    Zre=df."Z' (Ω)"
    Zimg=df."-Z'' (Ω)"
    Frequency=df."Frequency (Hz)"
    Z=df."Z (Ω)"
    Phase=df."-Phase (°)"

    datasets[file_name]=df

    empty!(Axis_Nyquist)
    empty!(Axis_Phase)
    empty!(Axis_Module)
    scatter!(Axis_Nyquist,Zre, Zimg)
    lines!(Axis_Phase,Frequency, Phase)
    lines!(Axis_Module,Frequency, Z)
    Axis_Nyquist.title="Nyquist"
    Axis_Phase.title="Bode_Phase Difference"
    Axis_Module.title="Bode_Modulus"
    autolimits!(Axis_Nyquist)
    autolimits!(Axis_Phase)
    autolimits!(Axis_Module)

    status[] = "Loaded: $(file_name)   ($(nrow(df)) points)"
    println("Loaded $(file_name)")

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
    ylabel="Current (A)")

    Axis_Nyquist=Axis(bottom[1,1],title="Nyquist",
        xlabel="Zre (Ω)", ylabel="-Zimg (Ω)")

    Axis_Phase=Axis(bottom[1,2],title="Phase difference",
        xlabel="Frequency (Hz)",ylabel="Phase difference (deg)",xscale=log10)

    Axis_Module=Axis(bottom[1,3],title="Module",
        xlabel="Frequency (Hz)",ylabel="Z (Ω)",xscale=log10, yscale=log10)

    # this runs every time files are dropped on the window
    on(events(Fig).dropped_files) do files
        for f in files
            try
                df=CSV.read(f,DataFrame)
                if "Z' (Ω)" in names(df) 
                    load_file_EIS!(f,Axis_Nyquist,Axis_Phase, Axis_Module, status)
                else 
                    load_file!(f, Axis_Potential, Axis_Current, status)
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
