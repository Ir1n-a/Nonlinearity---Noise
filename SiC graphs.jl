using DataFrames
using CSV
using GLMakie

datasets = Dict{String,DataFrame}()

function load_file_IV!(f,Axis_IV,Axis_V_difference, status)

    file_name=basename(f)
    if startswith(file_name, ".")       
        return
    end

    df=CSV.read(f,DataFrame)
    Current=df."WE(1).Current (A)"
    Measured_Potential=df."WE(1).Potential (V)"
    Applied_Potential=df."Potential applied (V)"

    datasets[file_name]=df

    empty!(Axis_IV)
    empty!(Axis_V_difference)
    lines!(Axis_IV,Measured_Potential,Current)
    lines!(Axis_V_difference, Applied_Potential, Measured_Potential .- Applied_Potential)
    Axis_IV.title="IV"
    Axis_V_difference.title="V_difference"
    autolimits!(Axis_IV)
    autolimits!(Axis_V_difference)

    status[] = "Loaded: $(file_name)   ($(nrow(df)) points)"
    println("Loaded $(file_name)")

end

function load_file_EIS!(f,Axis_Nyquist,Axis_Phase, Axis_Module, status)

    file_name=basename(f)
    if startswith(file_name, ".")       
        return
    end

    df=CSV.read(f,DataFrame)
    idx_EIS=df."-Z'' (Ω)" .>0
    Zre=df."Z' (Ω)"[idx_EIS]
    Zimg=df."-Z'' (Ω)"[idx_EIS]
    Frequency=df."Frequency (Hz)"[idx_EIS]
    Z=df."Z (Ω)"[idx_EIS]
    Phase=df."-Phase (°)"[idx_EIS]

    datasets[file_name]=df

    empty!(Axis_Nyquist)
    empty!(Axis_Phase)
    empty!(Axis_Module)
    lines!(Axis_Nyquist,Zre, Zimg)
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

    Fig=Figure(size=(1000,600))

    status=Observable("Drag a measurement file into this window")
    Label(Fig[0,1], status, fontsize=18, tellwidth=false)

    top    = GridLayout(Fig[1, 1])   # row for I–V
    bottom = GridLayout(Fig[2, 1])   # row for EIS
    

    Axis_IV=Axis(top[1,1],title = "IV",xlabel="Potential (V)",
    ylabel="Current (A)")
    Axis_V_difference=Axis(top[1,2],title = "Measured - Applied",
    xlabel="Va (V)", ylabel="Vm - Va (V)")


    Axis_Nyquist=Axis(bottom[1,1],title="Nyquist",
        xlabel="Zre (Ω)", ylabel="Zimg (Ω)")

    Axis_Phase=Axis(bottom[1,2],title="Phase difference",
        xlabel="Frequency",ylabel="Phase difference (deg)",xscale=log10)

    Axis_Module=Axis(bottom[1,3],title="Module",
        xlabel="Frequency",ylabel="Z (Ω)",xscale=log10, yscale=log10)

    on(events(Fig).dropped_files) do files
        for f in files
            try
                df=CSV.read(f,DataFrame)
                if "Frequency (Hz)" in names(df) 
                    load_file_EIS!(f,Axis_Nyquist,Axis_Phase, Axis_Module, status)
                else
                    load_file_IV!(f, Axis_IV, Axis_V_difference, status)
                end
            catch err
                status[] = "Could not read $(basename(f)) (see REPL)"
                @warn "Could not read $(f)" exception=err
            end
        end
    end

    display(Fig)
    return Fig

end

drop_window()
