#Pure Julia writer for the MAOS .bin file format, the counterpart of readbin.jl,
#writebin.py, and writebin.m. It needs no package or aolib.so.
#Usage:
#    include("writebin.jl"); using .Writebin
#    writebin(opd, "opd.bin"; header="dx=1/64\nox=-0.5\noy=-0.5")
#    writebin(Any[rand(3,3), SparseArrays.sparse([1.0 0; 0 2])], "cell.bin.gz")
#Conventions (the same as readbin.jl, so data read by readbin can be written back):
#  - A Julia array of size (nx, ny) is a MAOS array of nx*ny; a vector of length nx is nx*1, a
#    scalar 1*1. Both are column major, so no transpose is needed.
#  - Float64, Float32, ComplexF64, ComplexF32, Int64, Int32, Int16, and UInt8 are written as is.
#    Bool is written as UInt8, Int8 as Int16, UInt16 as Int32, UInt32 and UInt64 as Int64 (values
#    must fit), Float16 as Float32, and other real (complex) numbers as Float64 (ComplexF64).
#  - A SparseMatrixCSC of nx*ny is MAOS CSC of nx*ny, written with 64 bit indices. An all-zero
#    sparse matrix is written as an empty (0x0) array, as MAOS does.
#  - A cell array is an array whose element type is not a number (e.g., Vector{Any}, or
#    Matrix{Matrix{Float64}}), at most 2-d. `nothing` and empty elements are written as empty arrays.
#  - The header is key=value entries separated by newlines, which MAOS reads as keywords. For a
#    cell, it may also be an array of the headers of its elements (as readbin.jl returns them),
#    or a vector of them followed by the header of the cell (length+1 entries).
#File name: .bin is appended if it does not end with .bin, .bin.gz, or .bin.zst. .gz and .zst
#files are compressed with the gzip and zstd commands. The .fits format is not supported.
module Writebin
export writebin
import SparseArrays

#magic numbers (see sys/bin.h)
const M_CSP64=0x6400
const M_DSP64=0x6401
const M_DBL=0x6402
const M_INT64=0x6403
const M_CMP=0x6404
const M_INT32=0x6405
const M_FLT=0x6408
const M_ZMP=0x6409
const M_UINT8=0x640A
const M_INT16=0x640B
const MCC_ANY=0x6421
const M_SSP64=0x6430
const M_ZSP64=0x6432
const M_COMMENT=0x6500
const M_SKIP=0x6600

"Magic number of the element types written as is."
const type2magic=Dict{DataType, UInt32}(
    Float64=>M_DBL, Float32=>M_FLT, ComplexF64=>M_CMP, ComplexF32=>M_ZMP,
    Int64=>M_INT64, Int32=>M_INT32, Int16=>M_INT16, UInt8=>M_UINT8,
)
"Magic number of the sparse value types."
const sptype2magic=Dict{DataType, UInt32}(
    Float64=>M_DSP64, Float32=>M_SSP64, ComplexF64=>M_CSP64, ComplexF32=>M_ZSP64,
)
"The type an element type is written as (see the conventions above)."
function writetype(T::Type)
    haskey(type2magic, T) && return T
    T==Bool && return UInt8
    T==Int8 && return Int16
    T==UInt16 && return Int32
    (T==UInt32 || T==UInt64 || T==Int128 || T==UInt128) && return Int64
    T==Float16 && return Float32
    T==ComplexF16 && return ComplexF32
    T<:Real && return Float64
    T<:Complex && return ComplexF64
    nothing
end
"Whether x is a cell array (an array of non-numbers)."
iscell(x)=x isa AbstractArray && !(x isa SparseArrays.AbstractSparseMatrix) && writetype(eltype(x))===nothing
"MAOS dimensions (nx, ny) of an array of at most 2 dimensions."
function dims(x::AbstractArray)
    ndims(x)<=2 || error("writebin: array of $(ndims(x)) dimensions is not supported (at most 2)")
    (size(x,1), size(x,2))
end
"Magic number of the type of x (MCC_ANY for cells), used for the empty elements of a cell, like MAOS does. 0 if unknown."
function magic_of(x)
    x===nothing && return UInt32(0)
    x isa SparseArrays.AbstractSparseMatrix && return get(sptype2magic, writetype(eltype(x)), M_DSP64)
    iscell(x) && return MCC_ANY
    T=writetype(x isa AbstractArray ? eltype(x) : typeof(x))
    T===nothing ? UInt32(0) : type2magic[T]
end
"Convert a header to a string: a vector of lines is joined by newlines."
header2str(h)=h===nothing ? "" : h isa AbstractString ? String(h) : join(string.(vec(h)), "\n")
"""Write the header of an array (see write_bin_header in sys/bin.c): the text in a M_COMMENT
block padded with NUL to a multiple of 8 bytes (at least one NUL), then M_SKIP, magic, nx, ny."""
function write_header(io::IO, magic, nx, ny, text::AbstractString)
    if !isempty(text)
        str8=Vector{UInt8}(text)
        nlen8=((length(str8)+8)>>3)<<3
        write(io, htol(UInt32(M_COMMENT)), htol(UInt64(nlen8)), str8, zeros(UInt8, nlen8-length(str8)),
            htol(UInt64(nlen8)), htol(UInt32(M_COMMENT)))
    end
    write(io, htol(UInt32(M_SKIP)), htol(UInt32(magic)), htol(UInt64(nx)), htol(UInt64(ny)))
end
"Write the elements of an array in little endian order."
function write_data(io::IO, x::AbstractArray{T}) where T
    if ENDIAN_BOM==0x04030201 && isbitstype(T) #little endian: as is
        write(io, x isa Array ? x : collect(x))
    else
        for v in x
            if T<:Complex
                write(io, htol(real(v)), htol(imag(v)))
            else
                write(io, htol(v))
            end
        end
    end
end
"Write a sparse matrix (see X(spwritedata) in math/spbin.c)."
function write_sparse(io::IO, x::SparseArrays.AbstractSparseMatrix, text::AbstractString)
    T=writetype(eltype(x))
    T=T<:Complex ? (T==ComplexF32 ? ComplexF32 : ComplexF64) : (T==Float32 ? Float32 : Float64)
    x=SparseArrays.dropzeros(SparseArrays.SparseMatrixCSC{T,Int64}(x)) #a copy with sorted indices
    nz=SparseArrays.nnz(x)
    if nz==0 #MAOS writes empty sparse matrix without dimension
        write_header(io, sptype2magic[T], 0, 0, "")
        return
    end
    write_header(io, sptype2magic[T], size(x,1), size(x,2), text)
    write(io, htol(UInt64(nz)))
    write_data(io, x.colptr.-1) #0 based
    write_data(io, x.rowval.-1)
    write_data(io, SparseArrays.nonzeros(x))
end
"Write data (recursively for cells) with header (see writebin())."
function write_any(io::IO, data, header)
    if data===nothing
        write_header(io, 0, 0, 0, header2str(header))
    elseif data isa SparseArrays.AbstractSparseMatrix
        write_sparse(io, data, header2str(header))
    elseif iscell(data)
        nx, ny=dims(data)
        nel=length(data)
        hcell=header
        helem=nothing
        if header isa AbstractArray && nel>0 && length(header) in (nel, nel+1) #e.g., from readbin(...; header=true)
            #one header per element, optionally followed by that of the cell (as in writebin.m)
            helem=header[1:nel]
            hcell=length(header)==nel+1 ? header[nel+1] : nothing
        end
        write_header(io, MCC_ANY, nel==0 ? 0 : nx, nel==0 ? 0 : ny, header2str(hcell))
        i0=findfirst(x->x!==nothing, vec(data))
        magic0=i0===nothing ? UInt32(0) : magic_of(data[i0]) #type of empty elements
        for (i, x) in enumerate(data) #column major
            hi=helem===nothing ? nothing : helem[i]
            if x===nothing
                write_header(io, magic0, 0, 0, header2str(hi))
            else
                write_any(io, x, hi)
            end
        end
    else #numbers
        x=data isa AbstractArray ? data : fill(data)
        T=writetype(eltype(x))
        T===nothing && error("writebin: unsupported data type $(typeof(data))")
        if T!=eltype(x)
            if T==Int64 && eltype(x)<:Unsigned && !isempty(x) && maximum(x)>typemax(Int64)
                throw(OverflowError("writebin: value does not fit in Int64"))
            end
            x=convert(Array{T}, x)
        end
        nx, ny=x isa AbstractArray && ndims(x)==0 ? (1, 1) : dims(x)
        if length(x)==0
            nx=ny=0
        end
        write_header(io, type2magic[T], nx, ny, header2str(header))
        write_data(io, x)
    end
end
"Append .bin if fn does not have a recognized suffix, like MAOS does."
function outname(fn::AbstractString)
    fn=expanduser(fn)
    any(s->endswith(fn, s), (".bin", ".bin.gz", ".bin.zst")) ? fn : fn*".bin"
end
"""
    writebin(data, fn; header="")

Write data to a MAOS .bin file fn (see the conventions at the top of writebin.jl). Returns the
file name written. The file is written to a temporary file in the same folder and renamed at the
end, so that a reader never sees a partial file.
"""
function writebin(data, fn::AbstractString; header="")
    fn=outname(fn)
    fntmp=joinpath(dirname(abspath(fn)), "."*basename(fn)*".$(getpid()).tmp")
    try
        open(fntmp, "w") do io
            write_any(io, data, header)
        end
        if endswith(fn, ".gz")
            run(pipeline(`gzip -c $fntmp`, stdout=fntmp*".z"))
            mv(fntmp*".z", fntmp; force=true)
        elseif endswith(fn, ".zst")
            run(`zstd -q -f -o $(fntmp*".z") $fntmp`)
            mv(fntmp*".z", fntmp; force=true)
        end
        mv(fntmp, fn; force=true)
    finally
        rm(fntmp; force=true)
        rm(fntmp*".z"; force=true)
    end
    fn
end
end #end module
