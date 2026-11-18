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
    Axis_IV.title=file_name&"_IV"
    Axis_V_difference.title=file_name&"_V_difference"
    autolimits!(Axis_IV)
    autolimits!(Axis_V_difference)

    status[] = "Loaded: $(file_name)   ($(nrow(df)) points)"
    println("Loaded $(file_name)")

end


function drop_window()

    Fig=Figure(size=(1100,500))

    status=Observable("Drag a measurement file into this window")
    Label(Fig[0,1:2], status, fontsize=18)

    Axis_IV=Axis(Fig[1,1],title = "IV",xlabel="Potential (V)",
    ylabel="Current (A)")
    Axis_V_difference=Axis(Fig[1,2],title = "Measured Potential - Applied Potential",
    xlabel="Applied Potential (V)", ylabel="Measured Potential - Applied Potential (V)")

    on(events(Fig).dropped_files) do files
        for f in files
            try
                load_file_IV!(f, Axis_IV, Axis_V_difference, status)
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
