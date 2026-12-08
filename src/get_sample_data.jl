"""
    get_sample_data()

Returns a small sample data set from publicly available version 9 of the GTAP database.

### Args:
- None

### Returns:
A named tuple with
- `hData`: a dictionary with sample aggregated data
- `hParameters`: a dictionary with sample aggregated parameters
- `hSets`: a dictionary with sample aggregated sets
       
### Example:

`julia
(; hData, hParameters, hSets) = get_sample_data()
`
"""
function get_sample_data()
    sample = JLD2.load_object(joinpath(@__DIR__, "assets", "example.jld2"))
    # Rebuild the serialized label indexes under the running Julia version.
    for inputs in (sample.hData, sample.hParameters)
        for (key, value) in inputs
            if value isa NamedArray
                inputs[key] = NamedArray(Array(value), Tuple(names(value)), Tuple(dimnames(value)))
            end
        end
    end
    return sample
end
