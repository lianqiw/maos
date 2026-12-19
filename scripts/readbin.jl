#Pure Julia reader for the MAOS .bin and .fits file formats, the counterpart of writebin.jl,
#readbin.py, and readbin.m. It needs no aolib.so.
#Usage:
#    include("readbin.jl"); using .Readbin
#    res=readbin("Res_1.bin")              #the data
#    res, header=readbin("Res_1.bin"; header=true) #also the header (keywords)
#    res, fns=readmany("Res_*.bin")        #many files, combined into one array if possible
#Results:
#  - Dense arrays have the stored type (Float64, Float32, ComplexF64, ComplexF32, Int64, Int32,
#    Int16, or UInt8) and size (nx, ny). map_t and loc_t arrays are read as plain arrays; their
#    parameters are in the header. Empty arrays are [].
#  - Sparse arrays are SparseMatrixCSC{T,Int64} of the stored value type.
#  - Cells are Array{Any} of size (nx, ny) of the elements.
#  - A .fits file with several images (HDUs) is a Vector{Any} of them. FITS BSCALE and BZERO
#    are applied, as in readbin.py.
#  - The header is the text stored with the data (key=value entries separated by newlines).
#    For a cell, if any element has a header, it is an Array{Any} of the element headers (the
#    header of the cell itself is then dropped), as in readbin.m; otherwise that of the cell.
#    For a .fits file, it is the cards other than the structural ones, one per line.
#File name: if it does not exist, the suffixes .bin, .bin.gz, .fits, .fits.gz, .bin.zst, and
#.fits.zst are tried in turn, like MAOS does. gzip and zstd compression are detected from the
#content and decompressed with the gzip and zstd commands.
#File format: see readbin.m and sys/bin.c.
module Readbin
export readbin, readmany
import SparseArrays
import Glob
import NaturalSort #for natural sorting
import RecursiveArrayTools #convert array of array to higher dimensional array

#magic numbers (see sys/bin.h)
const MCC_ANY=0x6421
const M_COMMENT=0x6500
const M_SKIP=0x6600
const M_EOD=0x64FF
"Element type of the dense arrays"
const magic2type=Dict{UInt32, DataType}(
    0x6402=>Float64,
    0x6403=>Int64,
    0x6404=>ComplexF64,
    0x6405=>Int32,
    0x6408=>Float32,
    0x6409=>ComplexF32,
    0x640A=>UInt8,
    0x640B=>Int16,
)
"Value and index types of the sparse arrays"
const magic2sptype=Dict{UInt32, Tuple{DataType, DataType}}(
    0x6400=>(ComplexF64, Int64),
    0x6401=>(Float64, Int64),
    0x6406=>(ComplexF64, Int32),
    0x6407=>(Float64, Int32),
    0x6432=>(ComplexF32, Int64),
    0x6430=>(Float32, Int64),
    0x6433=>(ComplexF32, Int32),
    0x6431=>(Float32, Int32),
)
"Element type of the FITS BITPIX values (8 is unsigned)"
const bitpix2type=Dict{Int, DataType}(-64=>Float64, -32=>Float32, 64=>Int64, 32=>Int32, 16=>Int16, 8=>UInt8)
const FITS_BS=2880 #FITS block size

"Read n elements of type T, big endian (FITS) or little endian (.bin)."
function readarr(io::IO, T::DataType, n::Integer, big::Bool)
    x=Vector{T}(undef, n)
    read!(io, x) #EOFError if truncated
    big ? ntoh.(x) : ltoh.(x)
end
"Read a little endian number of type T."
readnum(io::IO, T::DataType)=ltoh(read(io, T))
"Read the next magic number, skipping the M_SKIP padding. Returns M_EOD at the end of file."
function readmagic(io::IO)
    while true
        eof(io) && return UInt32(M_EOD)
        magic=readnum(io, UInt32)
        magic==M_SKIP || return magic
    end
end
"""Read the header of the next array in a .bin file (see write_bin_header in sys/bin.c): zero or
more keyword blocks [M_COMMENT, nlen (uint64), nlen bytes of text, nlen, M_COMMENT], an optional
M_SKIP padding, then the magic number (uint32), nx and ny (uint64). Returns (magic, nx, ny, header)."""
function read_bin_header(io::IO)
    header=""
    magic=readmagic(io)
    while magic&0xFFFF==M_COMMENT
        nlen=readnum(io, UInt64)
        buf=read(io, nlen)
        length(buf)==nlen || throw(EOFError())
        header*=strip(String(buf), '\0')
        nlen2=readnum(io, UInt64)
        magic2=readmagic(io)
        (nlen==nlen2 && magic==magic2) || error("readbin: header verification failed at $(position(io))")
        magic=readmagic(io)
    end
    nx=ny=0
    if magic!=M_EOD
        nx=Int(readnum(io, UInt64))
        ny=Int(readnum(io, UInt64))
    end
    magic, nx, ny, header
end
"Read a FITS card (80 characters) as ASCII, or nothing at the end of file."
function readcard(io::IO)
    buf=read(io, 80)
    length(buf)==80 || return nothing
    String(map(b->b<0x80 ? b : UInt8('?'), buf))
end
"The integer value of a FITS card."
cardint(card)=parse(Int, strip(split(card[11:end], '/')[1]))
"""Read the header of the next FITS HDU (as read_fits_header in sys/bin.c; IMAGE extensions only).
Returns (T, nx, ny, header), with T=nothing at the end of file. The header is the cards after the
NAXISn cards, one per line, without trailing spaces, except EXTEND, PCOUNT, GCOUNT, and END; the
text of COMMENT cards; and CONTINUE cards appended to the previous line."""
function read_fits_header(io::IO)
    card=readcard(io)
    card===nothing && return nothing, 0, 0, ""
    (startswith(card, "SIMPLE") || startswith(card, "XTENSION= 'IMAGE")) ||
        error("readbin: unknown data format in fits file at $(position(io)): $card")
    next()=something(readcard(io), "")
    bitpix=cardint(next())
    naxis=cardint(next())
    naxis<=3 || error("readbin: fits files with NAXIS=$naxis are not supported")
    nc=1
    if naxis>2 #complex numbers are stored with NAXIS1=2
        nc=cardint(next())
        nc in (1, 2) || error("readbin: if NAXIS=3, NAXIS1 must be 2 for complex numbers")
    end
    nx=naxis>0 ? cardint(next()) : 0
    ny=naxis>1 ? cardint(next()) : (naxis==1 ? 1 : 0)
    lines=String[]
    ncard=3+naxis #cards read in this page
    isend=false
    while !isend
        for _ in ncard+1:36 #the rest of the page
            card=readcard(io)
            card===nothing && error("readbin: fits header is truncated")
            isend && continue
            key=strip(card[1:8])
            if key=="END"
                isend=true
            elseif key=="PCOUNT" || key=="GCOUNT"
                cardint(card)==(key=="PCOUNT" ? 0 : 1) || error("readbin: only PCOUNT=0 and GCOUNT=1 are supported")
            elseif key!="EXTEND"
                text=rstrip(key in ("COMMENT", "CONTINUE") ? card[11:end] : card)
                if !isempty(text)
                    if key=="CONTINUE" && !isempty(lines)
                        lines[end]*=text
                    else
                        push!(lines, text)
                    end
                end
            end
        end
        ncard=0
    end
    haskey(bitpix2type, bitpix) || error("readbin: unsupported fits BITPIX=$bitpix")
    T=bitpix2type[bitpix]
    if nc==2
        T<:AbstractFloat || error("readbin: unsupported complex fits BITPIX=$bitpix")
        T=Complex{T}
    end
    T, nx, ny, join(lines, "\n")
end
"The value of a FITS keyword in a header (as returned by read_fits_header()), or nothing."
function fits_value(header::AbstractString, key::AbstractString)
    for line in split(header, '\n')
        if strip(line[1:min(8, end)])==key && length(line)>10 && line[9]=='='
            return tryparse(Float64, strip(split(line[11:end], '/')[1]))
        end
    end
    nothing
end
"Read the next image of a FITS file. Returns (data, header, eod), with eod=true at the end of file."
function read_fits(io::IO)
    T, nx, ny, header=read_fits_header(io)
    T===nothing && return [], header, true
    nx*ny==0 && return [], header, false
    res=reshape(readarr(io, T, nx*ny, true), nx, ny)
    pad=mod(-sizeof(T)*nx*ny, FITS_BS) #data is padded to multiple of 2880 bytes
    pad>0 && read(io, pad)
    bscale=something(fits_value(header, "BSCALE"), 1.0)
    bzero=something(fits_value(header, "BZERO"), 0.0)
    if bscale!=1 || bzero!=0 #physical value
        if T<:Integer && bscale==1 && bzero==round(bzero) #keep integer type, e.g., signed 8 bit
            res=res.+Int64(bzero)
        else
            res=res.*bscale.+bzero
        end
    end
    res, header, false
end
"Read the next array of a .bin file (recursively for cells). Returns (data, header, eod), with eod=true at the end of data."
function read_bin(io::IO)
    magic, nx, ny, header=read_bin_header(io)
    magic==M_EOD && return [], header, true
    m=magic&0xFFFF #derived types, e.g., map_t (0x016402), are read as the underlying array
    if m==MCC_ANY #cell array
        res=Array{Any}(undef, nx, ny)
        hres=Array{Any}(undef, nx, ny)
        for i in 1:nx*ny
            res[i], hres[i], eod=read_bin(io)
            eod && error("readbin: cell array is truncated: read $(i-1) of $(nx*ny) elements")
        end
        if any(h->!isempty(h), hres)
            header=hres
        end
        return res, header, false
    end
    (m==0 || nx*ny==0) && return [], header, false #M_0: an empty element of a cell
    if haskey(magic2type, m)
        return reshape(readarr(io, magic2type[m], nx*ny, false), nx, ny), header, false
    elseif haskey(magic2sptype, m) #nz, column pointers (ny+1), row indices (nz), values (nz)
        V, I=magic2sptype[m]
        nz=Int(readnum(io, UInt64))
        nz==0 && return SparseArrays.spzeros(V, nx, ny), header, false #no index or value arrays follow
        colptr=Int64.(readarr(io, I, ny+1, false)).+1 #1 based
        rowval=Int64.(readarr(io, I, nz, false)).+1
        nzval=readarr(io, V, nz, false)
        return SparseArrays.SparseMatrixCSC{V,Int64}(nx, ny, colptr, rowval, nzval), header, false
    else
        error("readbin: invalid magic number $(string(magic, base=16)) at $(position(io))")
    end
end
"Open a file, decompressing it (to memory) if it is gzip or zstd compressed."
function open_decompressed(fn::AbstractString)
    head=open(io->read(io, 4), fn)
    if length(head)>=2 && head[1:2]==[0x1f, 0x8b] #gzip
        return IOBuffer(read(`gzip -dc $fn`))
    elseif head==[0x28, 0xb5, 0x2f, 0xfd] #zstd
        return IOBuffer(read(`zstd -q -dc $fn`))
    end
    open(fn)
end
"""
    readbin(fn; header=false)

Read a MAOS .bin or .fits file (optionally .gz or .zst compressed; the suffixes are tried if fn
does not exist). Returns the data, or (data, header) with `header=true`. See the comments at the
top of readbin.jl for the types returned.
"""
function readbin(fn::AbstractString; header::Bool=false)
    fn=expanduser(fn)
    if !isfile(fn) #same order as readbin.py
        suf=findfirst(s->isfile(fn*s), (".bin", ".bin.gz", ".fits", ".fits.gz", ".bin.zst", ".fits.zst"))
        suf===nothing && error("readbin: $fn not found (also tried .bin, .bin.gz, .fits, .fits.gz, .bin.zst, .fits.zst)")
        fn*=(".bin", ".bin.gz", ".fits", ".fits.gz", ".bin.zst", ".fits.zst")[suf]
    end
    isfits=occursin(r"\.fits(\.gz|\.zst)?$", fn)
    io=open_decompressed(fn)
    res, hdr=try
        if isfits #each image (HDU) is an array
            out=Any[]
            hout=Any[]
            while true
                x, h, eod=read_fits(io)
                eod && break
                push!(out, x)
                push!(hout, h)
            end
            length(out)==1 ? (out[1], hout[1]) : (out, hout)
        else
            x, h, _=read_bin(io)
            x, h
        end
    finally
        close(io)
    end
    header ? (res, hdr) : res
end
"Read many bin files and return the result in a big array"
function readmany(fns::String)::Any
    res=[]
    fnall=isabspath(fns) ? Glob.glob(lstrip(fns, '/'), "/") : Glob.glob(fns) #glob() takes relative patterns only
    fnall=sort(fnall,lt=NaturalSort.natural)
    for fn in fnall
        append!(res, [readbin(fn)])
    end
    try
        res=convert(Array, RecursiveArrayTools.VectorOfArray(res))
    catch e
        println("readmany: unable to convert")
    end
    res,fnall
end
end #end module
