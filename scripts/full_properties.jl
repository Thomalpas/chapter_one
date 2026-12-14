using CSV, DataFrames

# Set up

script_location = try
    ARGS[1]
catch
    "local"
end

hill_exponent = try parse(Int, ARGS[2])
catch
    2
end

if hill_exponent == 2
    first_sims = [1:1000:86001;]
elseif hill_exponent == 1
    first_sims = [1:1000:72001;]
end

for win_size in [100, 200, 400]
    for sampling_resolution in [1,2,4]

        full_properties = DataFrame()

        for first_sim in first_sims

            last_sim = first_sim + 999

            if hill_exponent == 2
            # need a lil catch for my mismatch - we only have 86398 which survived burnin
                if first_sim == 86001
                    last_sim = 86398
                end
            elseif hill_exponent == 1
                # need a lil catch for my mismatch - we only have 72232 which survived burnin
                if first_sim == 72001
                    last_sim = 72232
                end
            end

            network_properties = CSV.read("./out/network_properties/hill_$(hill_exponent)_network_property_dataframe_$(first_sim)_$(last_sim).csv", DataFrame)

            timeseries_properties = CSV.read("./out/timeseries_properties/hill_$(hill_exponent)_winsize_$(win_size)_resolution_$(sampling_resolution)_timeseries_properties_$(first_sim)_$(last_sim).csv", DataFrame)

            dataframe = innerjoin(timeseries_properties, network_properties, on = [:network => :foodweb_id, :approaching_extinction => :extinction_id, :species => :original_species_id])

            append!(full_properties, dataframe)
        end

        CSV.write("./out/full_properties/hill_$(hill_exponent)_full_$(win_size)_dataframe_$(sampling_resolution).csv", full_properties)

    end
end


