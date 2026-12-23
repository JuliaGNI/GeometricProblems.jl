"""
    min_allocated([n::Int = 5,] f, args...; kw...)

Warm up `f(args...; kw...)` once, then evaluate `@allocated f(args...; kw...)` `n` times
and return the minimum byte count. Measuring through a function barrier avoids global-scope
boxing, and taking the minimum over warm readings filters sporadic runtime or cross-thread
allocation spikes.
"""
function min_allocated(n::Int, f::F, args...; kw...) where {F}
    f(args...; kw...)
    bytes = typemax(Int)
    for _ in 1:n
        bytes = min(bytes, @allocated f(args...; kw...))
    end
    return bytes
end
min_allocated(f::F, args...; kw...) where {F} = min_allocated(5, f, args...; kw...)
