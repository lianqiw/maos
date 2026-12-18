#!/usr/bin/env python3
"""Generate scripts/libaos.py, the ctypes Python bindings of aolib.so.

Usage:
    lib2py.py [srcdir [output]]

    srcdir: MAOS source tree (the directory containing maos/, aos/, mex/).
        Defaults to the parent directory of this script.
    output: file to write. Defaults to srcdir/scripts/libaos.py.

Inputs:
    Function declarations and struct definitions are parsed (with
    maos_parse.py) from srcdir/aos/*.h and srcdir/sys/scheduler_client.h
    (functions named aolib_X in aos/aolib.h are exported as X), and the type
    generic math routines from the declaration macros of srcdir/math/*.h,
    except maos_parse.MATH_SKIP (routines numpy and scipy provide).
    maos/parms.h and maos/types.h are not used.

Output:
    A Python module that does "from interface import *" (scripts/interface.py
    provides lib, the ctypes types, py2cell, ct2py, make_class, ...) and
    defines one wrapper per parsed C function that has arguments. The code of
    each wrapper is stored as a string and compiled when the function is first
    used (module __getattr__), so that importing is fast. Each math routine is
    also available without the type prefix (generic_function() in
    interface.py), which selects the routine by the dtype of its data. For each
    function, the C prototype is used as the docstring; restype is set; numpy
    and Python values are converted to C types; pointer-to-pointer arguments
    (type**) and leading real*/double* arguments are treated as outputs and
    returned (after the C return value, if any) instead of taken as inputs.
    Structs used by the wrappers are recreated with make_class(). Functions
    with an argument or return type that cannot be mapped are skipped and
    reported on stdout.

The build (aos/Makefile.am) runs this script when the headers change
(scripts/libaos.py is not tracked by git). Progress (one line per
function, plus unknown types and skipped functions) is printed to stdout.
"""
#2019-07-18 First version, derived from lib2mex.py

#from __future__ import print_function
import os, sys, re
import maos_parse
from pathlib import Path
import json
import glob
fnout=None
if len(sys.argv)>3 or (len(sys.argv)>1 and sys.argv[1] in ('-h','--help')):
    print('Usage: '+sys.argv[0]+' [srcdir [output]]', file=sys.stderr)
    sys.exit(0 if len(sys.argv)<=3 else 1)
if len(sys.argv)>1:
    srcdir=sys.argv[1]
    if len(sys.argv)>2:
        fnout=sys.argv[2]
else:
    srcdir=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if fnout is None:
    fnout=srcdir+'/scripts/libaos.py'
if not os.path.isdir(srcdir+'/maos/'):
    sys.exit('lib2py.py: '+srcdir+' is not the maos source dir (no maos/ subdirectory)')
simu_all=list();
headerlist=sorted(glob.glob(srcdir+'/aos/*.h'))
headerlist.append(srcdir+'/sys/scheduler_client.h')
structs=maos_parse.parse_structs('', headerlist)
funcs=maos_parse.parse_func('',headerlist)
mathfuncs, generic=maos_parse.parse_math(srcdir)
for name, val in mathfuncs.items(): #the aos functions take precedence
    funcs.setdefault(name, val)
generic={k:v for k,v in generic.items() if k not in funcs} #a generic name must not hide a function
#Opaque types: declared (typedef struct X X;) but defined only in the source.
#They are handled in Python as c_void_p returned by and passed back to C.
opaque=set()
for fn in headerlist:
    with open(fn, encoding='utf-8') as fp:
        for m in re.finditer(r'typedef\s+struct\s+(\w+)\s+(\w+)\s*;', fp.read()):
            if m.group(2) not in structs:
                opaque.add(m.group(2))
opaque.add('pts_t') #subapertures: kept as a C object as the fields beyond loc_t are lost in numpy
opaque.add('rand_t') #random stream (math/random.h): made by rand_new()
#Enum constants (e.g., PTYPE_MF of enum PTYPE in aos/shwfs.h), exported as module level integers.
enums={}
for fn in headerlist:
    with open(fn, encoding='utf-8') as fp:
        txt=re.sub(r'/\*.*?\*/|//[^\n]*', '', fp.read(), flags=re.S)
    for m in re.finditer(r'\benum\s*\w*\s*\{([^}]*)\}', txt):
        val=-1
        for entry in m.group(1).split(','):
            entry=entry.strip()
            if not entry:
                continue
            name, _, expr=entry.partition('=')
            name=name.strip()
            if expr.strip():
                try:
                    val=int(expr.strip(), 0)
                except ValueError:
                    val=enums.get(expr.strip())
                    if val is None:
                        break #an expression that is not handled: skip the rest of the enum
            else:
                val+=1
            enums[name]=val

verbose=1 #verbose message
#map between MAOS C types and python types
aotype2py={
    'dmat':('cell','M_DMAT'),
    'lmat':('cell',0x6403),
    'imat':('cell',0x6405),
    'cmat':('cell','M_CMAT'),
    'smat':('cell',0x6408),
    'zmat':('cell',0x6409),
    'cell':('cell',0x6421),
    'map_t':('cell','M_DMAT'),
    'loc_t':('loc','M_DMAT'),
    'dsp':('cell','M_DSP'),
    'csp':('cell','M_CSP'),
    'ssp':('cell',0x6430),#M_SSP64
    'zsp':('cell',0x6432),#M_ZSP64
    'char':('c_char',0),
    'double':('c_double',0),
    'float':('c_float',0),
    'real':('c_real',0),
    'size_t':('c_size_t',0),
    'long':('c_long',0),
    'int':('c_int',0),
    'uint32_t':('c_uint',0),
    'uint64_t':('c_ulonglong',0),
    'void':('',0),
}
#Functions with a loc_t* that is not const which do not change its coordinates: they keep a
#reference to the grid (a copy kept alive with the result is fine) or change only the map or
#stat of the C object.
LOC_KEEP={'pywfs_new', 'pywfs_simu', 'locfft_new', 'loc_create_stat_do', 'loc_free_map', 'loc_free_stat'}
funname_cur='' #the function being wrapped (for LOC_KEEP)
#process variable type
def handle_type(argtype, argname, leading, isconst=False):
    """Map one C function argument to Python wrapper code.

    Parameters:
        argtype: C type as returned by maos_parse.parse_func (e.g. "dmat*").
        argname: argument name, possibly with a "[n]" array suffix.
        leading: true if all preceding arguments were outputs. A real*,
            double*, or float* argument that is not const is then taken as a
            scalar output. An array of fixed size (real name[n]) is an output
            of n numbers, or an input of n numbers if it is const.
        isconst: the argument is declared const. An array argument that is
            not const may be modified by C: it is converted to a variable
            before the call and written back to the Python array after the
            call if the conversion made a copy (see cell.writeback()).

    Returns:
        (py2c, prep_type, prep_in, prep_out, pyarg_out, post_call):
        py2c: expression passed to the C function.
        prep_type: struct type name if the argument is a struct (its
            make_class definition must be emitted), else None or ''.
        prep_in: code line(s) converting the Python input before the call.
        prep_out: code line(s) allocating storage for an output argument.
            Non-empty means the argument is an output, not a Python input.
        pyarg_out: expression returning the output value to Python, or ''.
        post_call: code line(s) to run after the call, or ''.
        If the type is not supported, every element (or py2c/argname) is
        'Unknown', which makes the caller skip the function.
    """
    if argname.count('[')>0 and argname[-1]==']' and argtype in ('real', 'double', 'float'):
        nel=argname[argname.find('[')+1:-1]
        if nel.isdigit(): #fixed size array: input if const, otherwise output
            argname=argname[:argname.find('[')]
            ctype={'real':'c_real', 'double':'c_double', 'float':'c_float'}[argtype]
            if isconst:
                return (f'py2fixed({argname},{ctype},{nel})', None, '', '', '', '')
            return (argname, None, '', f'    {argname}=({ctype}*{nel})()\n', f'np.array({argname})', '')
    if argtype=='anyarray':
        argtype='cell*'
    elif argtype=='panyarray':
        argtype='cell**'

    if (len(argtype)>3 and argtype[-3:]=='***') or argname.count('[')>0: #unknown
        return ('Unknown', 'Unknown','Unknown','Unknown', 'Unknown', '')
    elif argtype[-2:]=='**': #output
        isout=1
        isref=1
        argtype=argtype[:-2]
    elif argtype in ('real*', 'double*', 'float*') and leading and not isconst: #leading scalar pointers are output
        isout=2
        isref=1
        argtype=argtype[:-1]
    elif argtype[-1:]=='*': #pointer
        isout=0
        isref=1
        argtype=argtype[:-1]
    else:
        isout=0
        isref=0

    if argtype=='loccell' and isref and not isout: #grids
        return (f'py2loccellref({argname})', None, '', '', '', '')
    iscell=''
    if argtype[-4:]=='cell': #a typed cell (dcell, dccell, lcell, dspcell, ...) gives the type of its elements
        iscell=',iscell=1' #an array or a list of arrays is a cell of them (as_cell())
        elem=argtype[:-4]
        while len(elem)>1 and elem[-1]=='c': #nested cell: dccell, cccell
            elem=elem[:-1]
        argtype={'d':'dmat','l':'lmat','i':'imat','c':'cmat','s':'smat','z':'zmat','dsp':'dsp','csp':'csp','ssp':'ssp','zsp':'zsp','map':'map_t'}.get(elem, 'cell')

    pytype,tid=aotype2py.get(argtype, (None,None))
    prep_type=None #make classes
    prep_in=''  #convert input
    prep_out='' #allocation storage for C output 
    pyarg_out='' #return output value
    post_call='' #after the call
    if pytype is None and argtype in opaque and isref and not isout: #opaque handle from C
        py2c=argname
    elif pytype is None: #represent as a struct
        if structs.get(argtype,None) and isout==1: #struct**: C may read and set the pointer (e.g., a struct field)
            return (f'{argname}_c', argtype, f'    {argname},{argname}_c=py2structpp({argname},{argtype})\n', '', argname, '')
        elif structs.get(argtype,None) :
            #prep_type=argtype+'=make_class(\''+argtype+'\''+','+json.dumps(structs.get(argtype,None))+')'
            prep_type=argtype
            #py2c='pointer(dict_to_struct('+argname+', struct='+argtype+'))'
            py2c=argname
            if isref: #pointer to struct
                if isconst:
                    prep_in=f'    if isinstance({argname}, dict): {argname}=pointer(dict_to_struct({argname}, struct={argtype})) \n'
                else: #C may change the arrays of a dict: write back the converted ones
                    prep_in=(f'    {argname}_s=dict_to_struct({argname}, struct={argtype}) if isinstance({argname}, dict) else None\n'
                             f'    if {argname}_s is not None: {argname}=pointer({argname}_s)\n')
                    post_call=f'    writeback_struct({argname}_s)\n'
            else: #struct passed by value
                prep_in=f'    if isinstance({argname}, dict): {argname}=dict_to_struct({argname}, struct={argtype}) \n'
        else:
            print('Unknown argument:', argtype, argname)
            pytype='Unknown'
            py2c='Unknown'
            argname='Unknown'
        
    elif pytype=='cell':#arbitrary array
        if isref and not isout and not isconst: #C may modify it: write back to a converted copy
            prep_in=f'    {argname}_c=py2cell({argname},{tid},1{iscell})\n'
            py2c=f'py2ref({argname}_c)'
            post_call=f'    writeback({argname}_c)\n'
        elif isref and isout:
            py2c='py2cellref({},{})'.format(argname, tid)
        elif isref: #input: a C object (ctypes pointer, e.g., a struct field) is passed as is
            py2c='py2cellin({},{}{})'.format(argname, tid, iscell)
        else:
            py2c='py2cell({},{}{})'.format(argname, tid, iscell)
    else:
        py2c=pytype+'('+argname+')'
        if isref: #pointer input
            if pytype=='loc' and isout==1: #loc_t** output: C sets the pointer
                py2c='byref('+argname+')'
            elif pytype=='loc': #None is NULL
                #C may change the coordinates of a loc_t* that is not const: no copy (the
                #functions that only keep a reference to the grid take a copy)
                inout=not isconst and funname_cur not in LOC_KEEP
                py2c='py2locref('+argname+(', 1)' if inout else ')')
            elif pytype in ('c_double', 'c_float', 'c_real') and isout: #scalar output
                py2c='byref('+argname+')'
            elif pytype in ('c_double', 'c_float', 'c_real') and isconst: #array input, in the type of the library (c_real: float with --disable-double)
                py2c='np.ascontiguousarray({},dtype={}).ctypes.data_as(c_void_p)'.format(argname, pytype)
            elif pytype in ('c_double', 'c_float', 'c_real'): #array that C may modify: used without a copy
                py2c='py2ptrinout({},{})'.format(argname, pytype)
            elif pytype=='c_char':
                py2c='py2charp('+argname+')' #None is NULL
            elif pytype=='': #void*: a C object or the data of a numpy array (used without a copy if C may modify it)
                py2c='py2voidp('+argname+(')' if isconst else ', 1)')
            else:
                py2c=argname+'.ctypes.data_as(c_void_p)'

    if isout==1: #pointer to pointer argument is an output (C allocates the object)
        prep_out=f'    {argname}=POINTER({pytype})()\n' #create memory for pointer to pointer (output)
        if prep_type:
            pyarg_out=argname #generic struct stay in ctypes
        else:
            pyarg_out='ct2py('+argname+')'
    elif isout==2: #function pointer input is output for scalar value
        prep_out=f'    {argname}={pytype}()\n'
        pyarg_out=argname+'.value'

    return (py2c, prep_type, prep_in, prep_out, pyarg_out, post_call)

#process function return type
def handle_output(funtype, funname):
    """Map a C function return type to Python wrapper code.

    Parameters:
        funtype: C return type (not 'void').
        funname: C function name.

    Returns:
        (fun_rtn, fun_val, str_def):
        fun_rtn: code line setting lib.<funname>.restype ('Unknown' in it if
            the type is not supported).
        fun_val: expression converting the result "out" to Python.
        str_def: struct type name if the result is a struct, else None.
    """
    if funtype[-1:]=='*': #pointer
        ispointer=1;
        funtype=funtype[:-1]
    else:
        ispointer=0
    if funtype[-4:]=='cell':
        funtype='cell'
    fun_rtn,fun_tid=aotype2py.get(funtype, (None,None))
    str_def=None
    if fun_rtn is None and funtype in opaque and ispointer: #opaque handle
        #c_void_p(out) keeps the full pointer width when passed back to C.
        return ('    lib.'+funname+'.restype=c_void_p', 'c_void_p(out)', None)
    if fun_rtn is None:#represent as a struct
        if structs.get(funtype, None):
            str_def=funtype
            #strdef[funtype]=structs[funtype]
            fun_rtn=funtype #'make_class(\''+funtype+'\''+','+json.dumps(structs.get(funtype,None))+')'
        else:
            print('Unknown output:', funtype, funname)
            fun_rtn='Unknown'
    if ispointer:
        if str_def:
            #make_class() gives None for a struct with a field that cannot be
            #mapped (e.g., a function pointer): the result is then an opaque handle.
            fun_val='out if '+str_def+' else c_void_p(out)'
            fun_rtn='POINTER('+fun_rtn+') if '+str_def+' else c_void_p'
        else:
            fun_val='ct2py(out)'
            fun_rtn='POINTER('+fun_rtn+')'
    else:
        fun_val='out'
    if len(fun_rtn)==0:
        fun_rtn='None'
    return ('    lib.'+funname+'.restype='+fun_rtn, fun_val, str_def)

#Generate one Python wrapper per C function.
strdef={} #definition of structs
funcalls=list() #(name, code) of each wrapper
pyargs={} #Python argument names of each wrapper
constargs={} #C function name: positions of its const array arguments
for funname in funcs: #loop over functions
    funname_cur=funname
    funtype=funcs[funname][0]  #function return type
    funargs=funcs[funname][1]  #Function arguments
    funname2=funcs[funname][2] #C function name
    if len(funargs)==0 and not (funtype[-1:]=='*' and funtype[:-1] in opaque):
        continue #only functions that make an opaque handle may have no argument
    
    fundef='' #definition of functions

    #Define Python function
    pyargin='' #python function definition arguments
    argin=''   #arguments passing to C function
    pyargout=''  #output from python function
    prepin=''
    postcall='' #code after the C call
    if funtype!='void': #with C outupt
        fun_rtn, fun_val, str_def=handle_output(funtype, funname2)
        pyargout+=fun_val+','
        argout='out='
        if structs.get(str_def, None):
            strdef[str_def]=structs[str_def]
    else:
        argout=''

    leading=1 #only output arguments so far
    const_pos=[] #positions of the const array arguments in the C call (checked by AOLIB_STRICT)
    docin=[]  #(Python name, direction) of the arguments, for the docstring
    docout=['the return value'] if funtype!='void' else [] #what the Python function returns
    for ipos, arg in enumerate(funargs): #loop over the arguments
        argtype=arg[0]
        argname=arg[1]

        #Rename arguments that would shadow Python keywords, builtins, the
        #loc class of interface.py, or the local variable "out".
        basename=argname.split('[')[0]
        if basename in ['loc','input','in','out','str','string','len','format','type','min','max']:
            argname=basename+'_'+argname[len(basename):]
        if argtype=='number': #literal numbers or strings
            argin+=('c_char_p(b'+argname+')' if argname.startswith('"') else argname)+','
            leading=0
        else: #variables
            py2c, prep_type, prep_in, prep_out, pyarg_out, post_call=handle_type(argtype, argname, leading, len(arg)>2 and arg[2])
            postcall+=post_call
            if len(arg)>2 and arg[2] and ('py2cell' in py2c or 'py2loc' in py2c):
                const_pos.append(ipos)
            pyname=argname.split('[')[0]
            if pyarg_out:
                docout.append(pyname)
            if not prep_out or len(funargs)==1:
                conv=py2c+(prep_in or '') #the conversion of the argument
                inout=not (len(arg)>2 and arg[2]) and ('py2ptrinout(' in conv or 'writeback(' in (post_call or '') or (', 1)' in conv and any(
                    s in conv for s in ('py2cell(', 'py2locref(', 'py2voidp('))))
                docin.append((pyname, 'in/out: C may change it in place' if inout else 'in'))
            if not prep_out:
                leading=0
            argin+=py2c+',' #input argument to C function
            if prep_type and structs.get(prep_type, None):
                strdef[prep_type]=structs.get(prep_type, None)
            if prep_in: #C function input preparation
                prepin+=prep_in
            if prep_out:
                prepin+=prep_out
            if pyarg_out:
                pyargout+=pyarg_out+','
            if not prep_out or len(funargs)==1: #when only 1 argument, assume is also input for Python function
                pyargin+=argname.split('[')[0]+','#python function input argument (without the size of a fixed array)
    if verbose:
        print(funname, pyargin)
    if len(pyargin)>0 and pyargin[-1]==',':
        pyargin=pyargin[0:-1]
    if len(argin)>0 and argin[-1]==',':
        argin=argin[0:-1]
    if len(pyargout)>0 and pyargout[-1]==',':
        pyargout=pyargout[0:-1]
    if len(prepin)>0 and prepin[-1]=='\n':
        prepin=prepin[0:-1]
    fundef+='def '+funname+'('+pyargin+'):'   #def function
    #C definition as documentation
    fundef+='\n    """'+funtype+' '+funname2+'('
    for arg in funargs:
        fundef+=(arg[1] if arg[0]=='number' else ('const ' if len(arg)>2 and arg[2] else '')+arg[0]+' '+arg[1])+', '
    if len(funargs)>0:
        fundef=fundef[:-2]
    fundef+=');'
    if docin:
        fundef+='\n\n    Args: '+'; '.join(f'{n} ({d})' for n, d in docin)
    if docout:
        fundef+='\n    Returns: '+', '.join(docout)
    fundef+='"""'
    if funtype!='void':
        fundef+='\n'+fun_rtn          #C function return type
    if len(prepin)>0:
        fundef+='\n'+prepin          #C function arguments
    struct_rtn=fun_val.startswith('out if ') #a pointer to a struct, opaque if the struct cannot be mapped
    if funtype!='void' and (fun_val=='c_void_p(out)' or (fun_val=='out' and 'POINTER(' in fun_rtn) or struct_rtn):
        #The returned C object may keep pointers to the converted arguments
        #(e.g., a struct that borrows its input). Keep them alive with it.
        fundef+='\n    _args=('+argin+(',' if argin else '')+')'
        fundef+='\n    out=lib.'+funname2+'(*_args)'
        if fun_val=='c_void_p(out)':
            fundef+='\n    out=c_void_p(out)'
            pyargout=pyargout.replace('c_void_p(out)', 'out', 1)
        elif struct_rtn:
            fundef+='\n    if not '+fun_val.split(' ')[2]+': out=c_void_p(out)'
            pyargout=pyargout.replace(fun_val, 'out', 1)
        fundef+='\n    if out: out._keep=_args'
    else:
        fundef+='\n    '+argout+'lib.'+funname2+'('+argin+')'
    if postcall:
        fundef+='\n'+postcall.rstrip('\n')
    if len(pyargout)>0:
        fundef+='\n    return '+pyargout

    if(fundef.find('Unknown'))>-1:
        print('skip', funname)
    else:
        funcalls.append((funname, fundef))
        if const_pos:
            constargs[funname2]=const_pos
        pyargs[funname]=[a for a in pyargin.split(',') if a]

#Generic names of the math routines: the type of the key argument selects the routine.
pygeneric={}
for gname, g in generic.items():
    types={p:c for p,c in g['types'].items() if c in pyargs}
    if not types:
        continue
    args=pyargs[next(iter(types.values()))]
    key=g['key']
    if key is not None and key not in args: #renamed to not shadow a Python name
        key=key+'_' if key+'_' in args else None
    pygeneric[gname]={'types':types, 'pos':args.index(key) if key else None, 'key':key}

#The code of the module after the wrappers: compiles a wrapper when it is first used, and
#makes the generic names. The routines of a generic name are not public: the generic
#name selects the one for the type of the data, so no data is converted because the
#name and the type differ.
RUNTIME='''
import os as _os
if _os.environ.get('AOLIB_STRICT', '0') not in ('', '0'):
    strict_lib(_const_args) #check that const array arguments are not changed by C
_typed={c:g for g, info in _generic.items() for c in info['types'].values()}
_private={}
def _wrapper(name):
    """The wrapper of name, compiled when it is first used (typed routines in _private)."""
    if name in _typed:
        if name not in _private:
            ns={}
            exec(_src[name], globals(), ns)
            _private[name]=ns[name]
        return _private[name]
    return __getattr__(name)
def __getattr__(name):
    """Compile the wrapper of name when it is first used."""
    if name in _typed:
        raise AttributeError(f"{name} is not public: use {_typed[name]}, which calls the routine for the type of the data")
    if name in _src:
        exec(_src[name], globals())
        return globals()[name]
    if name in _generic:
        fun=generic_function(name, _generic[name], _wrapper)
        globals()[name]=fun
        return fun
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
def __dir__():
    return sorted((set(globals())|set(_src)|set(_generic))-set(_typed))
__all__=sorted((set(_src)|set(_generic)|{k for k in globals() if not k.startswith('_')})-set(_typed))
'''
with open(fnout, 'w', encoding='utf-8', newline='\n') as fpout:
    print("#!/usr/bin/env python3", file=fpout)
    print("\n#Do not modify! This file is automatically generated by lib2py.py.", file=fpout)
    print('"""Python bindings of aolib.so: the functions of MAOS aos/ and the math routines of math/.\n\n'
          'Each C function is a Python function of the same name, compiled when it is first used.\n'
          'The type generic math routines are available only without the type prefix (e.g., pinv\n'
          'for dpinv, spinv, cpinv, zpinv), which calls the routine for the type of its data.\n"""', file=fpout)
    print("from interface import *", file=fpout)
    #a struct embedded by value in another (e.g., the cfg of an object) is made first
    order=[]
    def add_struct(name, seen=()):
        if name in order or name in seen:
            return
        for ftype in strdef[name].values():
            if ftype in strdef:
                add_struct(ftype, seen+(name,))
        order.append(name)
    for argtype in strdef:
        add_struct(argtype)
    for argtype in order:
        print(argtype+'=make_class(\''+argtype+'\''+','+json.dumps(strdef[argtype])+', globals())', file=fpout)
    for name, val in enums.items():
        print(f'{name}={val}', file=fpout)
    print('_src={', file=fpout)
    for name, fundef in funcalls:
        print('    '+repr(name)+':'+repr(fundef)+',', file=fpout)
    print('}', file=fpout)
    print('_generic='+repr(pygeneric), file=fpout)
    print('_const_args='+repr(constargs), file=fpout)
    print(RUNTIME, end='', file=fpout)
