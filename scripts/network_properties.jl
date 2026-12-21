
using Arrow, DataFrames, stoch_befw, SparseArrays, Graphs, CSV, LinearAlgebra
using Sobol
import StatsBase.mean, StatsBase.std
import Combinatorics.combinations

include("../src/utils.jl")

function Tom_AJS(N::T;) where {T <: FoodWeb}

    itype = Pair{Set{typeof(N.species[1])}, Float64}
    overlaps = Vector{itype}()

    for i in 1:(richness(N)-1)
        s1 = N.species[i]
        s1suc = findnz(N.A[i,:])[1]
        s1pre = findnz(N.A[:,i])[1]
        s1set = union(s1suc, s1pre)

        for j in (i+1):richness(N)
            s2 = N.species[j]
            s2suc = findnz(N.A[j,:])[1]
            s2pre = findnz(N.A[:,j])[1]
            s2set = union(s2suc, s2pre)

            a = length(intersect(s1set, s2set))
            b = length(setdiff(s1set, s2set))
            c = length(setdiff(s2set, s1set))
            this_overlap = a/(a+b+c)

            push!(overlaps, Pair(Set((s1, s2)), this_overlap))

        end
    end

    return overlaps

end

# Step one, bring in data
first_sim, last_sim = try parse(Int, ARGS[1]), parse(Int, ARGS[2])
catch
    1, 20
end

script_location = try
    ARGS[3]
catch
    "local"
end

hill_exponent = try parse(Int, ARGS[4])
catch
    2
end

# Bring in the original food webs
# we're just going to read in the timeseries one file at a time (1000 webs)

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
    file = string("../../../../mnt/parscratch/users/bi1tma/hill_$(hill_exponent)_stress_timeseries_", first_sim, "_", last_sim, ".arrow")
elseif script_location == "local"
    file = string("./out/hill_$(hill_exponent)_stress_timeseries_", first_sim, "_", last_sim, ".arrow")
end

all_stress_timeseries = DataFrame(Arrow.Table(file))

original_food_webs = []
original_food_webs_idx = []

for i in [1:1:size(all_stress_timeseries)[1];]
    cov = round(all_stress_timeseries.σ[i][1]^2/(2 * all_stress_timeseries.θ[i][1]), digits = 5)
    theta = round(all_stress_timeseries.θ[i][1], digits = 5)
    push!(original_food_webs, FoodWeb(reshape(all_stress_timeseries.A[i], length(all_stress_timeseries.M[i]), length(all_stress_timeseries.M[i])), M = Vector{Float64}(all_stress_timeseries.M[i])))
    push!(original_food_webs_idx, string.(all_stress_timeseries.rep[i]).*"_".*string(cov).*"_".*string(theta))
end

original_food_webs
original_food_webs_idx

# Bring in the realised food webs 

if script_location == "HPC"
    pathwd = string("../../../../mnt/parscratch/users/bi1tma")
elseif script_location == "local"
    pathwd = string("./out")
end

realised_food_webs_df = Arrow.Table("$(pathwd)/timeseries_properties/hill_$(hill_exponent)_winsize_100_resolution_2_foodwebs_$(first_sim)_$(last_sim).arrow")
realised_food_webs_df = DataFrame(realised_food_webs_df)

realised_food_webs = []

for i in [1:1:size(realised_food_webs_df)[1];]
    push!(realised_food_webs, FoodWeb(reshape(realised_food_webs_df.A[i], length(realised_food_webs_df.M[i]), length(realised_food_webs_df.M[i])), M = Vector{Float64}(realised_food_webs_df.M[i])))
end

realised_food_webs

println("We good to go with network properties!")

# We can just add everything to the conversion DataFrame

df = CSV.read("$(pathwd)/timeseries_properties/hill_$(hill_exponent)_winsize_100_resolution_2_index_conversion_$(first_sim)_$(last_sim).csv", DataFrame)

# These first 2 columns can be used as a check

# Column 1: Calculate all realised food web indices

realised_foodweb_index = Vector{String}[]

for i in eachindex(realised_food_webs)
    push!(realised_foodweb_index, fill(realised_food_webs_df.realised_foodweb_id[i], richness(realised_food_webs[i])))
end

realised_foodweb_index = reduce(vcat, realised_foodweb_index)

@assert df.realised_foodweb_id == realised_foodweb_index

println("realised_foodweb_index done")

# Column 2: Species ID

species_id = Vector{Int64}[]

for i in eachindex(realised_food_webs)
    push!(species_id, [1:1:richness(realised_food_webs[i]);])
end

species_id = reduce(vcat, species_id)

@assert df.realised_species_id == species_id

println("species_id done")

# Network Property 1: is basal / this is really is producer - as a consumer can become basal when it loses all prey

is_basal = Vector{Int64}[]

for i in eachindex(realised_food_webs)
    # Which original food web does this realised food web come from?
    fw_idx = df.foodweb_id[findfirst(x -> x == realised_food_webs_df.realised_foodweb_id[i], df.realised_foodweb_id)]
    
    original_foodweb = original_food_webs[findfirst(x -> x == fw_idx, original_food_webs_idx)]

    # Which of these original species are extant?
    extant_species = df.original_species_id[findall(x -> x == realised_food_webs_df.realised_foodweb_id[i], df.realised_foodweb_id)]

    # Set up 
    fw_basal = zeros(richness(original_foodweb))

    # Producers are basal ∴ is_basal = 1
    prods = producers(original_foodweb)
    fw_basal[prods] .= 1.0

    # But which of these original producers are extant at the current timepoint?
    is_basal_realised = fw_basal[extant_species]

    push!(is_basal, is_basal_realised)
end

is_basal = reduce(vcat, is_basal)

df.is_basal = is_basal

println("is_basal done")

# Network Property 2: is primary consumer

is_primary_con = Vector{Int64}[]

for i in eachindex(realised_food_webs)
    # Which original food web does this realised food web come from?
    fw_idx = df.foodweb_id[findfirst(x -> x == realised_food_webs_df.realised_foodweb_id[i], df.realised_foodweb_id)]
    
    original_foodweb = original_food_webs[findfirst(x -> x == fw_idx, original_food_webs_idx)]

    # Which of these original species are extant?
    extant_species = df.original_species_id[findall(x -> x == realised_food_webs_df.realised_foodweb_id[i], df.realised_foodweb_id)]

    # Which are the surviving predators and producers?
    extant_producers = intersect(producers(original_foodweb), extant_species)
    extant_predators = intersect(predators(original_foodweb), extant_species)

    # Need predator indices too so we can slot the is primary con in the right place
    extant_predators_idx = indexin(extant_predators, extant_species)

    # Set up 
    fw_primary_con = zeros(length(extant_species))

    for j in eachindex(extant_predators)
        original_prey = preys_of(extant_predators[j], original_foodweb)

        if setdiff(original_prey, extant_producers) == Int64[]
            fw_primary_con[extant_predators_idx[j]] = 1.0
        end
    end

    push!(is_primary_con, fw_primary_con)
end

is_primary_con = reduce(vcat, is_primary_con)

df.is_primary_con = is_primary_con

println("is_primary_con done")

# Network Property 3: is intermediate

is_intermediate = Vector{Int64}[]

for i in eachindex(realised_food_webs)
    fw_intermed = zeros(richness(realised_food_webs[i]))
    cons = predators(realised_food_webs[i])
    prey = stoch_befw.preys(realised_food_webs[i])

    fw_intermed[intersect(cons, prey)] .= 1.0

    push!(is_intermediate, fw_intermed)
end

is_intermediate = reduce(vcat, is_intermediate)

df.is_intermediate = is_intermediate

# Network Property 4: is top

# Modified from BEFWM2.prey - indicates species with prey but no predators
# Note: does a top predator need prey?

top(A::AbstractSparseMatrix) = [i for i in 1:size(A, 1) if isempty(A[:, i].nzval) && !isempty(A[i, :].nzval)]

is_top = Vector{Int64}[]

for i in eachindex(realised_food_webs)
    fw_top = zeros(richness(realised_food_webs[i]))
    
    apex_preds = top(realised_food_webs[i].A)
    fw_top[apex_preds] .= 1.0

    push!(is_top, fw_top)
end

is_top = reduce(vcat, is_top)

df.is_top = is_top

println("is_top done")

# Network Property 5: is omnivore

is_omnivore = Vector{Int64}[]

for i in eachindex(realised_food_webs)

    fw_omnivores = zeros(richness(realised_food_webs[i]))
    
    for j in predators(realised_food_webs[i])

        # For each predator, do they consume from multiple trophic levels?
        if length(unique(trophic_levels(realised_food_webs[i])[preys_of(j, realised_food_webs[i])])) > 1
            fw_omnivores[j] = 1.0
        end
    end

    push!(is_omnivore, fw_omnivores)
end

is_omnivore = reduce(vcat, is_omnivore)

df.is_omnivore = is_omnivore

println("is_omnivore done")

# Network Property 6: is cannibal

is_cannibal = Vector{Int64}[]

for i in eachindex(realised_food_webs)

    fw_cannibals = zeros(richness(realised_food_webs[i]))
    
    for j in [1:1:richness(realised_food_webs[i]);]

        if realised_food_webs[i].A[j, j] == true
            fw_cannibals[j] = 1.0
        end
    end

    push!(is_cannibal, fw_cannibals)
end

is_cannibal = reduce(vcat, is_cannibal)

df.is_cannibal = is_cannibal

println("is_cannibal done")

# Old Network Property 10: is in loop - IMPOSSIBLE TO RUN

# Network Property 7: Trophic level

trophic_level = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    fw_trophic_level = trophic_levels(realised_food_webs[i])

    push!(trophic_level, fw_trophic_level)
end

trophic_level = reduce(vcat, trophic_level)
trophic_level = round.(trophic_level, sigdigits = 5)

df.trophic_level = trophic_level

# Network Property 8: n consumers

n_consumers = Vector{Int64}[]

for i in eachindex(realised_food_webs)

    fw_n_consumers = vec(sum(realised_food_webs[i].A, dims = 1))

    push!(n_consumers, fw_n_consumers)
end

n_consumers = reduce(vcat, n_consumers)

df.n_consumers = n_consumers

# Network Property 9: n resources

n_resources = Vector{Int64}[]

for i in eachindex(realised_food_webs)

    fw_n_resources = vec(sum(realised_food_webs[i].A, dims = 2))

    push!(n_resources, fw_n_resources)
end

n_resources = reduce(vcat, n_resources)

df.n_resources = n_resources

# Network Property 10: n links

n_links = Vector{Int64}[]

for i in eachindex(realised_food_webs)

    fw_n_links = (vec(sum(realised_food_webs[i].A, dims = 1)) .+ 
        vec(sum(realised_food_webs[i].A, dims = 2))) .-
        diag(realised_food_webs[i].A)

    push!(n_links, fw_n_links)
end

n_links = reduce(vcat, n_links)

df.n_links = n_links

# Network Property 11: Mean trophic similarity

mean_trophic_similarity = Vector{Float64}[]
max_trophic_similarity = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    similarities = Tom_AJS(realised_food_webs[i])

    fw_mean_similarity = zeros(richness(realised_food_webs[i]))
    fw_max_similarity = zeros(richness(realised_food_webs[i]))

    # for every species...
    for (j,k) in enumerate(realised_food_webs[i].species)
        
        species_similarity = Float64[]

        for l in eachindex(similarities)
            if k in similarities[l][1]
                push!(species_similarity, similarities[l][2])
            end
        end

        if length(similarities) > 0
            fw_mean_similarity[j] = mean(species_similarity)
            fw_max_similarity[j] = maximum(species_similarity)
        end
    end

    push!(mean_trophic_similarity, fw_mean_similarity)
    push!(max_trophic_similarity, fw_max_similarity)
end

mean_trophic_similarity = reduce(vcat, mean_trophic_similarity)
max_trophic_similarity = reduce(vcat, max_trophic_similarity)

# If we have no links, we have no similarity
mean_trophic_similarity[findall(x -> x === NaN, mean_trophic_similarity)] .= 0.0
max_trophic_similarity[findall(x -> x === NaN, max_trophic_similarity)] .= 0.0

mean_trophic_similarity = round.(mean_trophic_similarity, sigdigits = 5)
max_trophic_similarity = round.(max_trophic_similarity, sigdigits = 5)

df.mean_trophic_similarity = mean_trophic_similarity
df.max_trophic_similarity = max_trophic_similarity

# Network Property 12: Mean path length (centrality)

centrality = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    fw_graph = SimpleGraph(Graphs.symmetrize(realised_food_webs[i].A))
    
    fw_centrality = closeness_centrality(fw_graph)

    push!(centrality, fw_centrality)
end

centrality = reduce(vcat, centrality)
centrality = round.(centrality, sigdigits = 5)

df.centrality = centrality

# Network Property 13: Individual clustering

individual_clustering = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    fw_graph = SimpleDiGraph(realised_food_webs[i].A')

    species_clustering = zeros(richness(realised_food_webs[i]))

    for j in [1:1:richness(realised_food_webs[i]);]
        if length(all_neighbors(fw_graph, j)) > 2

            combos = combinations(all_neighbors(fw_graph, j), 2)

            possible_clustered_interactions = 0
            realised_clustered_interactions = 0

            for c in combos
                if realised_food_webs[i].A[c[1], c[2]] | realised_food_webs[i].A[c[2], c[1]]
                    realised_clustered_interactions = realised_clustered_interactions + 1
                end
                possible_clustered_interactions = possible_clustered_interactions + 1
            end

            species_clustering[j] = realised_clustered_interactions / possible_clustered_interactions
        end
    end

    push!(individual_clustering, species_clustering)

end

individual_clustering = reduce(vcat, individual_clustering)
individual_clustering = round.(individual_clustering, sigdigits = 5)

df.individual_clustering = individual_clustering

# Old Network Property 18: mean food chain length - IMPOSSIBLE


df

# CSV.write("/Users/bop21tdm/Documents/chapter_one/node_property_dataframes/node_property_dataframe.csv", df)

# Network Property 14: Proportion basal

proportion_basal = Vector{Float64}[]

for i in eachindex(realised_food_webs)
    fw_is_basal = df.is_basal[findall(x -> x == realised_food_webs_df.realised_foodweb_id[i], df.realised_foodweb_id)]
    fw_proportion_basal = sum(fw_is_basal)/length(fw_is_basal)
    
    push!(proportion_basal, repeat([fw_proportion_basal], inner = richness(realised_food_webs[i])))
end

proportion_basal = reduce(vcat, proportion_basal)
proportion_basal = round.(proportion_basal, sigdigits = 5)

df.proportion_basal = proportion_basal

# Network Property 15: Connectance

connectance = Vector{Float64}[]

for i in eachindex(realised_food_webs)
    fw_connectance = sum(realised_food_webs[i].A) / (richness(realised_food_webs[i].A)^2)
    push!(connectance, repeat([fw_connectance], inner = richness(realised_food_webs[i])))
end

connectance = reduce(vcat, connectance)
connectance = round.(connectance, sigdigits = 5)

df.connectance = connectance

# Network Property 16: Proportion cannibal

proportion_cannibal = Vector{Float64}[]

for i in eachindex(realised_food_webs)
    fw_proportion_cannibal = tr(realised_food_webs[i].A) / richness(realised_food_webs[i].A)
    push!(proportion_cannibal, repeat([fw_proportion_cannibal], inner = richness(realised_food_webs[i])))
end

proportion_cannibal = reduce(vcat, proportion_cannibal)
proportion_cannibal = round.(proportion_cannibal, sigdigits = 5)

df.proportion_cannibal = proportion_cannibal

# Network Property 17: Mean clustering coefficient

mean_clustering_coefficient = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    fw_graph = SimpleDiGraph(realised_food_webs[i].A')

    species_clustering = zeros(richness(realised_food_webs[i]))

    for j in [1:1:richness(realised_food_webs[i]);]
        if length(all_neighbors(fw_graph, j)) > 2

            combos = combinations(all_neighbors(fw_graph, j), 2)

            possible_clustered_interactions = 0
            realised_clustered_interactions = 0

            for c in combos
                if realised_food_webs[i].A[c[1], c[2]] | realised_food_webs[i].A[c[2], c[1]]
                    realised_clustered_interactions = realised_clustered_interactions + 1
                end
                possible_clustered_interactions = possible_clustered_interactions + 1
            end

            species_clustering[j] = realised_clustered_interactions / possible_clustered_interactions
        end
    end

    mean_species_clustering = repeat([mean(species_clustering)], inner = richness(realised_food_webs[i]))
    push!(mean_clustering_coefficient, mean_species_clustering)

end

mean_clustering_coefficient = reduce(vcat, mean_clustering_coefficient)
mean_clustering_coefficient = round.(mean_clustering_coefficient, sigdigits = 5)

df.mean_clustering_coefficient = mean_clustering_coefficient

# Network Property 18: Normalised generality

normalised_generality = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    fw_n_resources = vec(sum(realised_food_webs[i].A, dims = 2))
    standardised_fw_resources = fw_n_resources ./ (sum(realised_food_webs[i].A)/richness(realised_food_webs[i]))

    std_standardised_fw_resources = repeat([std(standardised_fw_resources)], inner = richness(realised_food_webs[i]))

    push!(normalised_generality, std_standardised_fw_resources)
end

normalised_generality = reduce(vcat, normalised_generality)
normalised_generality = round.(normalised_generality, sigdigits = 5)

# When there are no links, this becomes NaN - we are setting NaNs to 0 
normalised_generality[findall(x -> x === NaN, normalised_generality)] .= 0.0


df.normalised_generality = normalised_generality

# Network Property 19: Proportion herbivore

proportion_primary_consumer = Vector{Float64}[]

for i in eachindex(realised_food_webs)
    fw_is_primary_con = df.is_primary_con[findall(x -> x == realised_food_webs_df.realised_foodweb_id[i], df.realised_foodweb_id)]
    fw_proportion_primary_con = sum(fw_is_primary_con)/length(fw_is_primary_con)
    
    push!(proportion_primary_consumer, repeat([fw_proportion_primary_con], inner = richness(realised_food_webs[i])))
end

proportion_primary_consumer = reduce(vcat, proportion_primary_consumer)
proportion_primary_consumer = round.(proportion_primary_consumer, sigdigits = 5)

df.proportion_primary_consumer = proportion_primary_consumer

# Network Property 20: Proportion intermediate

proportion_intermediate = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    fw_intermed = zeros(richness(realised_food_webs[i]))
    cons = predators(realised_food_webs[i])
    prey = stoch_befw.preys(realised_food_webs[i])

    fw_intermed[intersect(cons, prey)] .= 1.0

    fw_proportion_intermediate = repeat([mean(fw_intermed)], inner = richness(realised_food_webs[i]))
    push!(proportion_intermediate, fw_proportion_intermediate)
end

proportion_intermediate = reduce(vcat, proportion_intermediate)
proportion_intermediate = round.(proportion_intermediate, sigdigits = 5)

df.proportion_intermediate = proportion_intermediate

# Network Property 21: normalised standard deviation of links

normalised_sd_links = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    fw_n_links = (vec(sum(realised_food_webs[i].A, dims = 1)) .+ 
        vec(sum(realised_food_webs[i].A, dims = 2))) .-
        diag(realised_food_webs[i].A)
    
    standardised_fw_n_links = fw_n_links ./ (sum(realised_food_webs[i].A)/richness(realised_food_webs[i]))
    
    std_standardised_fw_n_links = repeat([std(standardised_fw_n_links)], inner = richness(realised_food_webs[i]))

    push!(normalised_sd_links, std_standardised_fw_n_links)
end

normalised_sd_links = reduce(vcat, normalised_sd_links)
normalised_sd_links = round.(normalised_sd_links, sigdigits = 5)

# When there are no links, this becomes NaN - we are setting NaNs to 0 
normalised_sd_links[findall(x -> x === NaN, normalised_sd_links)] .= 0.0

df.normalised_sd_links = normalised_sd_links

# Network Property 22: links per species

links_per_species = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    fw_l_p_s = sum(realised_food_webs[i].A / richness(realised_food_webs[i]))
    
    l_p_s = repeat([fw_l_p_s], inner = richness(realised_food_webs[i]))

    push!(links_per_species, l_p_s)
end

links_per_species = reduce(vcat, links_per_species)
links_per_species = round.(links_per_species, sigdigits = 5)

df.links_per_species = links_per_species

# Network Property 23: mean of maximum trophic similarity

mean_of_max_trophic_similarity = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    similarities = Tom_AJS(realised_food_webs[i])

    fw_max_similarity = zeros(richness(realised_food_webs[i]))

    # for every species...
    for (j,k) in enumerate(realised_food_webs[i].species)
        
        species_similarity = Float64[]

        for l in eachindex(similarities)
            if k in similarities[l][1]
                push!(species_similarity, similarities[l][2])
            end
        end

        if length(similarities) > 0
            fw_max_similarity[j] = maximum(species_similarity)
        end

    end

    fw_mean_of_max = repeat([mean(fw_max_similarity)], inner = richness(realised_food_webs[i]))
    push!(mean_of_max_trophic_similarity, fw_mean_of_max)
end

mean_of_max_trophic_similarity = reduce(vcat, mean_of_max_trophic_similarity)
mean_of_max_trophic_similarity = round.(mean_of_max_trophic_similarity, sigdigits = 5)

# If we have no links, we have no similarity
mean_of_max_trophic_similarity[findall(x -> x === NaN, mean_of_max_trophic_similarity)] .= 0.0

df.mean_of_max_trophic_similarity = mean_of_max_trophic_similarity

# Network Property 24: Proportion omnivore

proportion_omnivore = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    fw_omnivores = zeros(richness(realised_food_webs[i]))
    
    for j in predators(realised_food_webs[i])

        # For each predator, do they consume from multiple trophic levels?
        if length(unique(trophic_levels(realised_food_webs[i])[preys_of(j, realised_food_webs[i])])) > 1
            fw_omnivores[j] = 1.0
        end
    end

    push!(proportion_omnivore, repeat([mean(fw_omnivores)], inner = richness(realised_food_webs[i])))

end

proportion_omnivore = reduce(vcat, proportion_omnivore)
proportion_omnivore = round.(proportion_omnivore, sigdigits = 5)

# Network Property 25: Characteristic path length

mean_centrality = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    fw_graph = SimpleGraph(Graphs.symmetrize(realised_food_webs[i].A))
    
    fw_centrality = closeness_centrality(fw_graph)

    push!(mean_centrality, repeat([mean(fw_centrality)], inner = richness(realised_food_webs[i])))
end

mean_centrality = reduce(vcat, mean_centrality)
mean_centrality = round.(mean_centrality, sigdigits = 5)

df.mean_centrality = mean_centrality

# Network Property 26: Richness

foodweb_richness = Vector{Int64}[]

for i in eachindex(realised_food_webs)

    push!(foodweb_richness, repeat([richness(realised_food_webs[i])], inner = richness(realised_food_webs[i])))

end

foodweb_richness = reduce(vcat, foodweb_richness)

df.foodweb_richness = foodweb_richness

# Network Property 27: Mean Trophic level

mean_trophic_level = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    push!(mean_trophic_level, repeat([mean(trophic_levels(realised_food_webs[i]))], inner = richness(realised_food_webs[i])))

end

mean_trophic_level = reduce(vcat, mean_trophic_level)
mean_trophic_level = round.(mean_trophic_level, sigdigits = 5)

df.mean_trophic_level = mean_trophic_level

# Network Property 28: Proportion top
top(A::AbstractSparseMatrix) = [i for i in 1:size(A, 1) if isempty(A[:, i].nzval) && !isempty(A[i, :].nzval)]

proportion_top = Vector{Float64}[]

for i in eachindex(realised_food_webs)
    fw_top = zeros(richness(realised_food_webs[i]))
    
    apex_preds = top(realised_food_webs[i].A)
    fw_top[apex_preds] .= 1.0

    push!(proportion_top, repeat([mean(fw_top)], inner = richness(realised_food_webs[i])))
end

proportion_top = reduce(vcat, proportion_top)
proportion_top = round.(proportion_top, sigdigits = 5)

df.proportion_top = proportion_top

# Network Property 29: vulnerability

normalised_vulnerability = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    fw_n_consumers = vec(sum(realised_food_webs[i].A, dims = 1))
    standardised_fw_consumers = fw_n_consumers ./ (sum(realised_food_webs[i].A)/richness(realised_food_webs[i]))

    std_standardised_fw_consumers = repeat([std(standardised_fw_consumers)], inner = richness(realised_food_webs[i]))

    push!(normalised_vulnerability, std_standardised_fw_consumers)
end

normalised_vulnerability = reduce(vcat, normalised_vulnerability)
normalised_vulnerability = round.(normalised_vulnerability, sigdigits = 5)

normalised_vulnerability[findall(x -> x === NaN, normalised_vulnerability)] .= 0.0

df.normalised_vulnerability = normalised_vulnerability


df

# CSV.write("/Users/bop21tdm/Documents/chapter_one/node_property_dataframes/foodweb_and_node_property_dataframe.csv", df)

# Do we want the model properties that went into building the sobol sequence?

params_set = generate_parameters(n = 10000)

Z_ratio = Vector{Float64}[]

for i in eachindex(realised_food_webs)

    original_foodweb_index = df.foodweb_id[findfirst(x -> x == realised_food_webs_df.realised_foodweb_id[i], df.realised_foodweb_id)]
    # the first number is the original food web index from 1-10000;
    numeric_fw_idx = parse(Int, (split(original_foodweb_index, "_")[1]))

    push!(Z_ratio, repeat([params_set.Z[numeric_fw_idx]], inner = richness(realised_food_webs[i])))

end

Z_ratio = reduce(vcat, Z_ratio)
Z_ratio = round.(Z_ratio, sigdigits = 5)

df.Z_ratio = Z_ratio

df

if script_location == "HPC"
    pathwd = string("../../../../mnt/parscratch/users/bi1tma")
elseif script_location == "local"
    pathwd = string("./out")
end

CSV.write("$(pathwd)/network_properties/hill_$(hill_exponent)_network_property_dataframe_$(first_sim)_$(last_sim).csv", df)
