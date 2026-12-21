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

            if script_location == "HPC"
                if hill_exponent == 2
                    # need a lil catch for my mismatch - we only have 89568 which survived burnin
                    if first_sim == 89001
                        last_sim = 89568
                    end
                elseif hill_exponent == 1
                    # need a lil catch for my mismatch - we only have 87454 which survived burnin
                    if first_sim == 87001
                        last_sim = 87454
                    end
                end
            end

            if script_location == "HPC"
                pathwd = string("../../../../mnt/parscratch/users/bi1tma")
            elseif script_location == "local"
                pathwd = string("./out")
            end
            
            network_properties = CSV.read("$(pathwd)/network_properties/hill_$(hill_exponent)_network_property_dataframe_$(first_sim)_$(last_sim).csv", DataFrame)

            timeseries_properties = CSV.read("$(pathwd)/timeseries_properties/hill_$(hill_exponent)_winsize_$(win_size)_resolution_$(sampling_resolution)_timeseries_properties_$(first_sim)_$(last_sim).csv", DataFrame)

            dataframe = innerjoin(timeseries_properties, network_properties, on = [:network => :foodweb_id, :approaching_extinction => :extinction_id, :species => :original_species_id])

            append!(full_properties, dataframe)
        end

        for set_θ in [0.01, 0.05, 0.25]
            for set_cov in [0.001, 0.005, 0.025]

                split_df = DataFrame([(net = net, cov = cov, theta = theta) for (net,cov,theta) in split.(dataframe.foodweb_id, "_")])
                full_df = hcat(split_df, dataframe)
                subset!(full_df, :cov => x -> x .== set_cov, :theta => y -> y .== set_theta)
                CSV.write("$(pathwd)/full_properties/hill_$(hill_exponent)_cov_$(set_cov)_theta_$(set_theta)_full_$(win_size)_dataframe_$(sampling_resolution).csv", full_properties)
            end
        end
    end
end




hill_exponent = 2
first_sim = 1
last_sim = 20
network_properties = CSV.read("./out/network_properties/hill_$(hill_exponent)_network_property_dataframe_$(first_sim)_$(last_sim).csv", DataFrame)

split_df = DataFrame([(net = net, cov = cov, theta = theta) for (net,cov,theta) in split.(network_properties.foodweb_id, "_")])

full_df = hcat(split_df, network_properties)

full_df

subset!(full_df, :cov => x -> x .== 0.05, :theta => y -> y .== 0.02)

full_df


split.(network_properties.foodweb_id, "_")