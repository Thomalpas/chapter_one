
using Arrow, DataFrames

# Step one, bring in data
hill_exponent = try parse(Int, ARGS[1])
catch
    2
end

function combine_data()
    hill = hill_exponent
    dat = DataFrame()

    if hill == 2
        for start in 1:1000:89001
            if start == 89001
                temp = DataFrame(
                    Arrow.Table("../../../../mnt/parscratch/users/bi1tma/hill_$(hill)_stochastic_burnin_$(start)_89568.arrow")
                )
            else
                temp = DataFrame(
                    Arrow.Table("../../../../mnt/parscratch/users/bi1tma/hill_$(hill)_stochastic_burnin_$(start)_$(start+999).arrow")
                )
            end

            dat = vcat(dat, temp)
        end
    elseif hill == 1
        for start in 1:1000:89001
            if start == 89001
                temp = DataFrame(
                    Arrow.Table("../../../../mnt/parscratch/users/bi1tma/hill_$(hill)_stochastic_burnin_$(start)_89487.arrow")
                )
            else
                temp = DataFrame(
                    Arrow.Table("../../../../mnt/parscratch/users/bi1tma/hill_$(hill)_stochastic_burnin_$(start)_$(start+999).arrow")
                )
            end

            dat = vcat(dat, temp)
        end
    end

    Arrow.write(
        "./out/hill_$(hill)_stochastic_burnin_combined.arrow",
        dat
    )
end

combine_data()