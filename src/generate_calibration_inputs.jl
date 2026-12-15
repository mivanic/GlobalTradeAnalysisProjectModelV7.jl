"""
    generate_calibration_inputs(model_container, start_data)

Builds the default GTAP calibration closure and seeds free variables from
benchmark prices and target flows on the model's existing active entries.

### Args:
- `model_container`: the model container with the current model
- `start_data`: a dictionary with the data representing the desired calibration level

### Returns

A named tuple with `fixed_calibration` for the closure and `data_calibration`
for fixed targets and solver starts.

"""
function generate_calibration_inputs(model_container::model_container_struct, start_data::AbstractDict{<:AbstractString})

    # We do not want to mess with user's fixed dictionary
    fixed = deepcopy(model_container.fixed)
    calibrate_start = deepcopy(model_container.data)
    data = model_container.data
    sets = model_container.sets

    # CAL-I
    fixed["α_qxs"] .= false
    fixed["σ_qxs"] = NamedArray(trues(size(data["σ_qxs"])), names(data["σ_qxs"]))
    for r ∈ sets["reg"]
        for c ∈ sets["comm"]
            mr = findfirst(x -> isfinite(x) && !iszero(x), data["α_qxs"][c, :, r])
            isnothing(mr) || (fixed["σ_qxs"][c, mr, r] = false)
        end
    end


    fixed["ϵ_qxs"] = NamedArray(trues(size(data["ϵ_qxs"])), names(data["ϵ_qxs"]))


    # CAL-II
    fixed["α_qintva"] .= false
    fixed["α_qfe"] .= false
    fixed["σ_vff"] = NamedArray(trues(size(data["σ_vff"])), names(data["σ_vff"]))
    fixed["σ_vff"]["capital", :, :] .= false
    fixed["σ_vif"] = NamedArray(trues(size(data["σ_vif"])), names(data["σ_vif"]))
    fixed["ϵ_qintva"] = NamedArray(trues(size(data["ϵ_qintva"])), names(data["ϵ_qintva"]))
    fixed["ϵ_qfe"] = NamedArray(trues(size(data["ϵ_qfe"])), names(data["ϵ_qfe"]))



    # CAL-III
    fixed["α_qfdqfm"] .= false
    fixed["α_qfa"] .= false
    fixed["σ_vf"] = NamedArray(trues(size(data["σ_vf"])), names(data["σ_vf"]))
    #fixed["σ_vf"][1, :, :] .= false
    for j in axes(start_data["vmfp"], 2),
        k in axes(start_data["vmfp"], 3)

        i = findfirst(!iszero, view(start_data["vmfp"], :, j, k))

        if !isnothing(i)
            fixed["σ_vf"][i, j, k] = false
        end
    end
    fixed["σ_vdf"] = NamedArray(trues(size(data["σ_vdf"])), names(data["σ_vdf"]))
    fixed["ϵ_qfdqfm"] = NamedArray(trues(size(data["ϵ_qfdqfm"])), names(data["ϵ_qfdqfm"]))
    fixed["ϵ_qfa"] = NamedArray(trues(size(data["ϵ_qfa"])), names(data["ϵ_qfa"]))



    # CAL-IV
    fixed["α_qpdqpm"] .= false
    fixed["β_qpa"] .= false
    fixed["ϵ_qpdqpm"] = NamedArray(trues(size(data["ϵ_qpdqpm"])), names(data["ϵ_qpdqpm"]))
    fixed["σ_vp"] = NamedArray(trues(size(data["σ_vp"])), names(data["σ_vp"]))
    #fixed["σ_vp"][1, :] .= false
    for j in axes(start_data["vmpp"], 2),
        i = findfirst(!iszero, view(start_data["vmpp"], :, j))
        if isnothing(i)
            expenditure = start_data["vdpp"][:, j] .+ start_data["vmpp"][:, j]
            i = findfirst(x -> isfinite(x) && x > 0, expenditure)
        end

        if !isnothing(i)
            fixed["σ_vp"][i, j] = false
        end
    end

    fixed["σ_vdp"] = NamedArray(trues(size(data["σ_vdp"])), names(data["σ_vdp"]))
    fixed["up"] = NamedArray(trues(size(data["up"])), names(data["up"])...)


    # CAL-V
    fixed["α_qgdqgm"] .= false
    fixed["α_qga"] .= false
    fixed["σ_vg"] = NamedArray(trues(size(data["σ_vg"])), names(data["σ_vg"]))
    fixed["σ_vg"][1, :] .= false
    # for j in axes(start_data["vmgp"], 2),
    #     i = findfirst(!iszero, view(start_data["vmgp"], :, j))

    #     if !isnothing(i)
    #         fixed["σ_vg"][i, j] = false
    #     end
    # end

    fixed["σ_vdg"] = NamedArray(trues(size(data["σ_vdg"])), names(data["σ_vdg"]))
    fixed["ϵ_qgdqgm"] = NamedArray(trues(size(data["ϵ_qgdqgm"])), names(data["ϵ_qgdqgm"]))
    fixed["ϵ_qga"] = NamedArray(trues(size(data["ϵ_qga"])), names(data["ϵ_qga"])...)



    # CAL-VI
    fixed["α_qidqim"] .= false
    fixed["α_qia"] .= false
    fixed["σ_vi"] = NamedArray(trues(size(data["σ_vi"])), names(data["σ_vi"]))
    fixed["σ_vi"][1, :] .= false
    # for j in axes(start_data["vmip"], 2),
    #     i = findfirst(!iszero, view(start_data["vmip"], :, j))

    #     if !isnothing(i)
    #         fixed["σ_vi"][i, j] = false
    #     end
    # end
    fixed["σ_vdi"] = NamedArray(trues(size(data["σ_vdi"])), names(data["σ_vdi"]))
    fixed["ϵ_qidqim"] = NamedArray(trues(size(data["ϵ_qidqim"])), names(data["ϵ_qidqim"]))
    fixed["ϵ_qia"] = NamedArray(trues(size(data["ϵ_qia"])), names(data["ϵ_qia"])...)


    # CAL-VII
    fixed["α_qtmfsd"] .= false
    fixed["σ_vtwr"] = NamedArray(trues(size(data["σ_vtwr"])), names(data["σ_vtwr"]))

    # CAL-VIII
    fixed["α_qinv"] .= false
    fixed["σ_qinv"] = NamedArray(trues(size(data["σ_qinv"])), names(data["σ_qinv"])...)
    fixed["σ_qinv"][1] = false
    fixed = merge(fixed, Dict("ϵ_qinv" => true))


    # CAL-IX
    fixed["ρ"] = NamedArray(falses(size(data["kb"])), names(data["kb"])...)
    fixed["σ_ρ"] = NamedArray(trues(size(data["kb"])), names(data["kb"])...)

    fixed["ppa"] .= false
    # Calibration uses the first vdpp value as its anchor.
    fixed["pfactwld"] = false
    fixed["vdpp"] = NamedArray(falses(size(data["vdpp"])), names(data["vdpp"]))
    fixed["vdpp"][1, 1] = true

    seed_calibration_flows!(calibrate_start, data, start_data, model_container.parameters["esubg"])
    seed_calibration_demand!(calibrate_start, data, model_container.parameters)
    seed_calibration_capital!(calibrate_start, model_container)

    for (key, (target, implied, active)) in calibration_shares(calibrate_start, data, start_data)
        for i in findall(active)
            value = fixed[key][i] ? target[i] : implied[i]
            if !isfinite(value) || (key != "σ_qinv" && value <= 0)
                throw(ArgumentError("Invalid calibration value for $(key)[$(i)]: $value"))
            end
            calibrate_start[key][i] = value
        end
    end
    anchor = fixed["vdpp"]
    datum = start_data["vdpp"][1, 1]
    if !isfinite(datum) || datum <= 0
        throw(ArgumentError("The fixed vdpp[1, 1] calibration datum must be positive"))
    end
    calibrate_start["vdpp"][anchor] .= start_data["vdpp"][anchor]
    return (fixed_calibration=fixed, data_calibration=calibrate_start)
end

function seed_calibration_demand!(data, benchmark, parameters)
    function seed_nest!(coefficients, prices, quantities, output, composite_price, elasticity, scale)
        all(x -> isfinite(x) && x > 0, quantities) || return
        all(x -> isfinite(x) && x > 0, prices) || return
        all(x -> isfinite(x) && x > 0, (output, composite_price, scale)) || return
        if elasticity == 0
            implied = scale .* quantities ./ output
        elseif elasticity == 1
            values = prices .* quantities
            implied = values ./ sum(values)
        elseif elasticity > 0
            implied = (prices ./ (scale * composite_price)) .* (scale .* quantities ./ output) .^ (1 / elasticity)
        else
            return
        end
        all(x -> isfinite(x) && x > 0, implied) && (coefficients .= implied)
        return nothing
    end

    changed(key) = !isequal(Array(data[key]), Array(benchmark[key]))
    armington = parameters["esubd"]
    for (nest, domestic_price, import_price, domestic_quantity, import_quantity, price, quantity) in (
        ("qpdqpm", "ppd", "ppm", "qpd", "qpm", "ppa", "qpa"),
        ("qgdqgm", "pgd", "pgm", "qgd", "qgm", "pga", "qga"),
        ("qidqim", "pid", "pim", "qid", "qim", "pia", "qia"),
        ("qfdqfm", "pfd", "pfm", "qfd", "qfm", "pfa", "qfa"),
    )
        any(changed, (domestic_quantity, import_quantity, price)) || continue
        coefficients = data["α_" * nest]
        scales = data["γ_" * nest]
        for i in CartesianIndices(data[quantity])
            idx = Tuple(i)
            active = isfinite.(coefficients[:, idx...]) .& (coefficients[:, idx...] .!= 0)
            any(active) || continue
            seed_nest!(view(coefficients, active, idx...),
                [data[domestic_price][i], data[import_price][i]][active],
                [data[domestic_quantity][i], data[import_quantity][i]][active],
                data[quantity][i], data[price][i], armington[first(idx), last(idx)], scales[i])
        end
    end

    for (nest, input_price, input_quantity, output, price, elasticity) in (
        ("qfa", "pfa", "qfa", "qint", "pint", "esubc"),
        ("qfe", "pfe", "qfe", "qva", "pva", "esubva"),
        ("qia", "pia", "qia", "qinv", "pinv", nothing),
    )
        any(changed, (input_price, input_quantity, output, price)) || continue
        coefficients = data["α_" * nest]
        for i in CartesianIndices(data[output])
            idx = Tuple(i)
            active = isfinite.(coefficients[:, idx...]) .& (coefficients[:, idx...] .!= 0)
            any(active) || continue
            σ = isnothing(elasticity) ? 0 : parameters[elasticity][i]
            seed_nest!(view(coefficients, active, idx...), data[input_price][:, idx...][active],
                data[input_quantity][:, idx...][active], data[output][i], data[price][i], σ, data["γ_" * nest][i])
        end
    end

    if changed("qxs")
        coefficients = data["α_qxs"]
        for i in CartesianIndices(data["qms"])
            c, r = Tuple(i)
            active = isfinite.(coefficients[c, :, r]) .& (coefficients[c, :, r] .!= 0)
            any(active) || continue
            seed_nest!(view(coefficients, c, active, r), data["pmds"][c, :, r][active],
                data["qxs"][c, :, r][active], data["qms"][i], data["pms"][i],
                parameters["esubm"][i], data["γ_qxs"][i])
        end
    end
    if changed("pint") || changed("pva")
        for i in CartesianIndices(data["qo"])
            idx = Tuple(i)
            seed_nest!(view(data["α_qintva"], :, idx...), [data["pint"][i], data["pva"][i]],
                [data["qint"][i], data["qva"][i]], data["qo"][i], data["po"][i],
                parameters["esubt"][i], data["γ_qintva"][i])
        end
    end
    if changed("ppa") || changed("yp")
        # Invert the CDE at fixed utility. Normalize its implicit expenditure index.
        for r in axes(data["ppa"], 2)
            price = Array(data["ppa"])[:, r]
            quantity = Array(data["qpa"])[:, r]
            income = data["yp"][r]
            population = data["pop"][r]
            substitution = Array(parameters["subpar"])[:, r]
            expansion = Array(parameters["incpar"])[:, r]
            implied = benchmark_cde_coefficients(price, quantity, population, data["up"][r],
                                                 substitution, expansion; income)
            if all(x -> isfinite(x) && x > 0, implied)
                data["β_qpa"][:, r] .= implied
            end
        end
    end
    return nothing
end

function calibration_flows(data, benchmark, target)
    active(key) = isfinite.(Array(benchmark[key])) .& (Array(benchmark[key]) .!= 0)
    flows = Dict()
    for (key, price, quantity, mask) in (
        ("vcif", "pcif", "qxs", active("α_qxs")),
        ("vtwr", "pt", "qtmfsd", active("α_qtmfsd")),
        ("evfp", "pfe", "qfe", active("α_qfe")),
        ("evos", "pes", "qes", active("α_qfe")),
        ("vdfp", "pfd", "qfd", Array(benchmark["vdfp"]) .> 0),
        ("vmfp", "pfm", "qfm", Array(benchmark["vmfp"]) .> 0),
        ("vdpp", "ppd", "qpd", trues(size(benchmark["vdpp"]))),
        ("vmpp", "ppm", "qpm", trues(size(benchmark["vmpp"]))),
        ("vdgp", "pgd", "qgd", Array(benchmark["vdgp"]) .> 0),
        ("vmgp", "pgm", "qgm", Array(benchmark["vmgp"]) .> 0),
        ("vdip", "pid", "qid", Array(benchmark["vdip"]) .> 0),
        ("vmip", "pim", "qim", Array(benchmark["vmip"]) .> 0),
    )
        observed = Array(target[key])
        seed_price = broadcast((p, _) -> p, Array(data[price]), mask)
        implied = seed_price .* Array(data[quantity])
        for i in findall(.!mask)
            if !isequal(observed[i], benchmark[key][i]) && !iszero(observed[i])
                throw(ArgumentError("Calibration target $(key)[$(i)] changes an inactive flow"))
            end
        end
        flows[key] = (observed=ifelse.(mask, observed, 0.0), implied=ifelse.(mask, implied, 0.0),
                      active=mask, quantity=quantity, price=seed_price)
    end
    return flows
end

function seed_calibration_flows!(data, benchmark, target, esubg)
    flows = calibration_flows(data, benchmark, target)
    for (key, (observed, _, active, quantity, price)) in flows
        for i in findall(active)
            isequal(observed[i], benchmark[key][i]) && continue
            if !(isfinite(observed[i]) && observed[i] > 0 && isfinite(price[i]) && price[i] > 0)
                throw(ArgumentError("Cannot seed active $(key)[$(i)] from its target and benchmark price"))
            end
            data[quantity][i] = observed[i] / price[i]
        end
    end

    # Keep benchmark composite quantities and reconcile their prices with the
    # new component expenditures. Recompute upper-nest expenditure totals.
    for (domestic, imported, price, quantity) in (
        ("vdpp", "vmpp", "ppa", "qpa"), ("vdfp", "vmfp", "pfa", "qfa"),
        ("vdgp", "vmgp", "pga", "qga"), ("vdip", "vmip", "pia", "qia"),
    )
        if isequal(Array(target[domestic]), Array(benchmark[domestic])) &&
           isequal(Array(target[imported]), Array(benchmark[imported]))
            continue
        end
        expenditure = flows[domestic].observed .+ flows[imported].observed
        for i in findall(expenditure .> 0)
            data[price][i] = expenditure[i] / data[quantity][i]
        end
        totals = vec(sum(expenditure; dims=1))
        if price == "ppa"
            data["yp"] .= totals
        elseif price == "pga"
            data["yg"] .= totals
            for r in axes(expenditure, 2)
                active = isfinite.(benchmark["α_qga"][:, r]) .& (benchmark["α_qga"][:, r] .!= 0)
                prices = data["pga"][active, r]
                quantities = data["qga"][active, r]
                elasticity = esubg[r]
                scale = data["γ_qga"][r]
                weights = elasticity == 0 ? quantities : prices .* quantities .^ (1 / elasticity)
                shares = weights ./ sum(weights)
                data["α_qga"][active, r] = shares
                data["pgov"][r] = if elasticity == 1
                    1 / (scale * prod((shares ./ prices) .^ shares))
                else
                    sum(shares .^ elasticity .* prices .^ (1 - elasticity))^(1 / (1 - elasticity)) / scale
                end
            end
        elseif price == "pia"
            quantities = ifelse.(expenditure .> 0, Array(data["qia"]), 0.0)
            data["pinv"] .= totals ./ vec(sum(quantities; dims=1))
        else
            active = totals .> 0
            pint = vec(Array(data["pint"]))
            qint = vec(Array(data["qint"]))
            pint[active] .= totals[active] ./ qint[active]
            data["pint"] .= reshape(pint, size(data["pint"]))
        end
    end
    if !isequal(Array(target["evfp"]), Array(benchmark["evfp"]))
        factor_value = dropdims(sum(flows["evfp"].observed; dims=1); dims=1)
        active = factor_value .> 0
        data["pva"][active] .= factor_value[active] ./ data["qva"][active]
    end
    if !isequal(Array(target["vtwr"]), Array(benchmark["vtwr"])) ||
       !isequal(Array(target["vcif"]), Array(benchmark["vcif"]))
        active = flows["vtwr"].active
        for i in findall(active)
            m, c, s, r = Tuple(i)
            data["α_qtmfsd"][i] = data["qtmfsd"][i] / data["qxs"][c, s, r]
        end
        data["qtm"] .= vec(sum(ifelse.(active, Array(data["qtmfsd"]), 0.0); dims=(2, 3, 4)))
    end
    if any(key -> !isequal(Array(target[key]), Array(benchmark[key])), ("vcif", "vmfp", "vmpp", "vmgp", "vmip"))
        imported(key) = ifelse.(flows[key].active, Array(data[flows[key].quantity]), 0.0)
        data["qms"] .= dropdims(sum(imported("vmfp"); dims=2); dims=2) .+
                       imported("vmpp") .+ imported("vmgp") .+ imported("vmip")
        trade_value = ifelse.(flows["vcif"].active, Array(data["pmds"] .* data["qxs"]), 0.0)
        import_value = dropdims(sum(trade_value; dims=2); dims=2)
        active = (Array(data["qms"]) .> 0) .& (import_value .> 0)
        data["pms"][active] .= import_value[active] ./ data["qms"][active]
    end
    if !isequal(Array(target["vkb"]), Array(benchmark["vkb"])) ||
       !isequal(Array(data["pinv"]), Array(benchmark["pinv"]))
        data["kb"] .= target["vkb"] ./ data["pinv"]
    end
    if !isequal(Array(target["psave"] .* target["qsave"]), Array(benchmark["psave"] .* benchmark["qsave"]))
        data["qsave"] .= target["psave"] .* target["qsave"] ./ data["psave"]
    end
    data["vdpp"] .= data["ppd"] .* data["qpd"]
    return nothing
end

function calibration_shares(data, benchmark, target)
    flows = calibration_flows(data, benchmark, target)
    shares = Dict()
    function normalized_share(key, flow, dims)
        a, b, active = flows[flow]
        shares[key] = (a ./ sum(a; dims), b ./ sum(b; dims), active)
    end
    normalized_share("σ_qxs", "vcif", 2)
    normalized_share("σ_vff", "evfp", 1)
    for (suffix, dom, imp) in (
        ("f", "vdfp", "vmfp"), ("p", "vdpp", "vmpp"),
        ("g", "vdgp", "vmgp"), ("i", "vdip", "vmip"),
    )
        a, b, dom_active = flows[dom]
        c, d, imp_active = flows[imp]
        target_total, seed_total = a .+ c, b .+ d
        shares["σ_v" * suffix] = (target_total ./ sum(target_total; dims=1),
                                   seed_total ./ sum(seed_total; dims=1), dom_active .| imp_active)
        shares["σ_vd" * suffix] = (a ./ target_total, b ./ seed_total, dom_active .& imp_active)
    end
    intermediate = dropdims(sum(flows["vdfp"].observed .+ flows["vmfp"].observed; dims=1); dims=1)
    factors = dropdims(sum(flows["evfp"].observed; dims=1); dims=1)
    pint_qint = Array(data["pint"] .* data["qint"])
    pva_qva = Array(data["pva"] .* data["qva"])
    activity = Array(benchmark["γ_qca"])
    shares["σ_vif"] = (intermediate ./ (intermediate .+ factors),
                       pint_qint ./ (pint_qint .+ pva_qva), isfinite.(activity) .& (activity .!= 0))
    a, b, active = flows["vtwr"]
    cif_target, cif_seed = flows["vcif"]
    shares["σ_vtwr"] = (a ./ reshape(cif_target, 1, size(cif_target)...),
                        b ./ reshape(cif_seed, 1, size(cif_seed)...), active)
    a, b, _ = flows["evos"]
    shares["σ_ρ"] = (vec(sum(a; dims=(1, 2))) ./ Array(target["vkb"]),
                    vec(sum(b; dims=(1, 2))) ./ Array(data["kb"] .* data["pinv"]), trues(size(data["kb"])))
    target_savings = Array(target["psave"] .* target["qsave"])
    seed_savings = Array(data["psave"] .* data["qsave"])
    shares["σ_qinv"] = (target_savings ./ sum(target_savings),
                        seed_savings ./ sum(seed_savings), trues(size(seed_savings)))
    return shares
end

function seed_calibration_capital!(data, mc)
    capital = mc.sets["endwc"]
    active = isfinite.(data["α_qfe"]) .& (data["α_qfe"] .!= 0)
    netinv = data["qinv"] .- data["δ"] .* data["kb"]
    world_netinv = sum(netinv)
    for r in axes(data["kb"], 1)
        kb = data["kb"][r]
        if isfinite(kb) && kb > 0
            data["ρ"][r] = sum(data["qe"][capital, r]) / kb
        end
        data["ke"][r] = data["qinv"][r] + (1 - data["δ"][r]) * kb
        mask = active[capital, :, r]
        services = Array(data["qes"][capital, :, r])[mask]
        prices = Array(data["pes"][capital, :, r])[mask]
        total = sum(services)
        if total > 0
            data["rental"][r] = sum(prices .* services) / total
            capital_value = data["pinv"][r] * kb
            net_income = total * data["rental"][r] - data["δ"][r] * capital_value
            if capital_value > 0 && net_income > 0
                data["rorc"][r] = net_income / capital_value
            end
        end
    end
    base_return = data["rorc"] ./ (data["ke"] ./ data["kb"]) .^ mc.parameters["rorflex"]
    if isfinite(world_netinv) && world_netinv > 0
        data["globalcgds"] = world_netinv
        data["pcgdswld"] = sum(data["pinv"] .* netinv) / world_netinv
        data["walras_sup"] = data["pcgdswld"] * world_netinv
    end
    data["walras_dem"] = sum(data["psave"] .* data["qsave"])
    all(x -> isfinite(x) && x > 0, base_return) || return nothing
    admissible(x) = isfinite(x) && x > 0 && mc.lower["α_qinv"] <= x <= mc.upper["α_qinv"]
    if mc.parameters["rordelta"] == 1
        rorg = sum(base_return) / data["ϵ_qinv"]
        coefficients = base_return ./ rorg
        returns = fill(rorg, size(base_return))
    else
        isfinite(world_netinv) && world_netinv > 0 || return nothing
        coefficients = netinv ./ world_netinv
        if !all(admissible, coefficients)
            coefficients = data["α_qinv"]
        end
        all(admissible, coefficients) || return nothing
        returns = base_return ./ coefficients
        rorg = sum(netinv .* returns) / world_netinv
    end
    all(admissible, coefficients) && isfinite(rorg) && rorg > 0 || return nothing
    data["α_qinv"] .= coefficients
    data["rore"] .= returns
    data["rorg"] = rorg
    return nothing
end
