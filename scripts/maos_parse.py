#!/usr/bin/env python3
"""Minimal C header parser shared by the MAOS code generators.

This module is imported (not run) by lib2py.py, lib2mex.py and maos2mex.py,
which use it to extract struct and function declarations from MAOS headers
(aos/*.h, sys/scheduler_client.h, maos/parms.h, maos/types.h), and the
declarations of the type generic math routines from the macros in math/*.h.

It is not a real C parser. Each header is flattened to a single line with
comments, #include and #define lines removed, and declarations are then found
with plain string searches. It relies on the formatting conventions of the
MAOS headers:

- struct bodies are not nested. Parsing of a file stops at the first struct
  whose body contains another '{' (e.g. an anonymous union), so structs that
  follow it in the same file are not seen.
- Every function argument has the form "type name" (after removing const and
  joining '*' to the type), or is a literal number, a string literal without
  spaces, or "...".
- A declaration "pyname=cname(args);" exports the C function cname under a
  different name. Functions named aolib_X (aos/aolib.h) are exported as X.

Functions:
    parse_file(srcdir, files): read and normalize header text.
    parse_structs(srcdir, files): return {struct name: {field: type}}.
    parse_func(srcdir, files): return {name: [return type, args, C name]}.
    parse_math(srcdir): the math routines for each type, and their generic names.
"""
import os
import re

def normalize(ln):
    """Normalize C header text for parsing (see parse_file())."""
    while True:
        start=ln.find('#include')
        if start==-1:
            start=ln.find('//')
        if start==-1:
            start=ln.find('#define')
        if start==-1:
            break
        end=ln.find('\n', start)
        if end==-1: #on the last line without a trailing newline
            ln=ln[0:start]
        else:
            ln=ln[0:start]+ln[end+1:]

    while True: #Remove all C style comments.
        start=ln.find('/*')
        end=ln.find('*/', start+2) #start+2: "/*/" does not close itself
        if start==-1 or end==-1:
            break
        ln=ln[0:start]+ln[end+2:]

    ln=ln.replace('\n',' ')
    ln=ln.replace(';','; ')
    ln=re.sub(r'format,[ ]*\.\.\.','format',ln) #drop variadic args after format
    ln=re.sub(r'[)][ ]*[(]',')(',ln) #replace space between ) and (
    ln=ln.replace('*','* ') #add space after *
    ln=re.sub(r'[ ]*[*]','*', ln) #remove space before *
    ln=re.sub(r'[ ]+',' ', ln) #remove double space
    ln=ln.replace('* *','**') #remove space between **
    return ln

def parse_file(srcdir, files):
    """Read C headers and return their text normalized for simple parsing.

    Parameters:
        srcdir: directory prepended (with '/') to each entry in files, or
            None/'' to use the entries as given.
        files: list of header file names.

    Returns:
        A list with one string per file, in the same order. Each string is
        the whole file on a single line with #include/#define lines, // and
        C comments removed, whitespace collapsed to single spaces, and '*'
        attached to the preceding type (e.g. "const dmat *a" -> "const dmat* a").
        "format, ..." is reduced to "format" to drop variadic arguments.

    Raises:
        OSError: if a file cannot be read.
    """
    lines=list()
    for fn in files:
        if srcdir is not None and len(srcdir)>0:
            fn=os.path.join(srcdir, fn)
        with open(fn, encoding='utf-8') as fpi:
            ln=fpi.read()
    
        #Remove lines (from the marker to end of line) starting with #include,
        #// or #define. Only the first marker type still present is searched
        #in each pass, so this repeats until none is left. The marker may be
        #mid-line (e.g. a trailing // comment); only the rest of the line goes.
        lines.append(normalize(ln))
    return lines
#parse C structs and its fields, and return variable name and type
def parse_structs(srcdir, files):
    """Parse struct definitions in C headers.

    Parameters:
        srcdir, files: as in parse_file().

    Returns:
        A dict mapping struct name to a dict of {field name: field type}.
        The name is the struct tag ("struct foo_t {...}") or, for an
        anonymous "typedef struct {...} foo_t;", the typedef name. Field
        types have 'struct' and 'const' removed and '*' attached
        (e.g. "dmat*"); only the first word of the type is kept, so multi
        word types such as "unsigned int" are recorded as "unsigned".
        Fields declared as "int a, b;" record only the last name.

        Parsing of a file stops at the first struct with a nested '{'
        (union or inner struct); see the module docstring. A 'struct'
        keyword without its own body (a forward declaration such as
        "typedef struct foo_t foo_t;", or a field "struct foo_t *p;") is
        skipped.

    Raises:
        OSError: if a file cannot be read.
    """
    lines=parse_file(srcdir, files)
    structs=dict()
    for ln in lines:
        end=0
        while True:
            struct=ln.find('struct', end)
            if struct==-1:
                break
            struct=struct+len('struct')
            start=ln.find('{', struct)
            if start==-1:
                break
            semi=ln.find(';', struct)
            if semi!=-1 and semi<start: #a declaration without a body ("typedef struct foo_t foo_t;" or a field)
                end=semi
                continue
            name=ln[struct+1:start]
            end0=ln.find('{', start+1)
            end=ln.find('}', start+1)
            if end==-1: #unterminated body
                break
            if end0!=-1 and end0<end:
                #print(struct, start, end0, end)
                #print (ln[struct:end])
                #print ("embeded {} are not supported")
                break
            fields=ln[start+1:end].split(';')
            if len(name)==0: #typedef struct {...} name;
                end0=ln.find(';', end+1)
                name=ln[end+1:end0]
            name=name.lstrip().rstrip()
            structs[name]=dict()
            for fi in fields:
                fi=fi.replace('struct','').replace('const','')
                #several fields of one type, e.g. "real thetax, thetay" or "real *a, *b"
                #(not split inside parentheses, e.g. a function pointer)
                parts=fi.split(',') if '(' not in fi else [fi]
                first=parts[0].split()
                if len(first)<2:
                    continue
                for decl in [' '.join(first[1:])]+parts[1:]:
                    tmp=decl.split()
                    if not tmp:
                        continue
                    fname=tmp[-1].lstrip('*')
                    #the stars of a pointer to pointer, e.g. "char *const *p" is char**
                    stars=''.join(t for t in tmp[:-1] if set(t)<=set('*'))+'*'*(len(tmp[-1])-len(fname))
                    structs[name][fname]=first[0]+stars
    return structs

#parse C functions
def parse_func(srcdir, files):
    """Parse function declarations in C headers.

    Every "name(...)" in the normalized text is examined. The two words
    before '(' are taken as the return type and name, and the text inside
    () as the comma separated arguments. Anything with nested parentheses
    (function pointers, macros with arguments) is skipped, as is anything
    with fewer than two words before '(' or with an argument that is a
    single word other than a number, a string literal or "..." (this includes
    "()"). A function declared with "(void)" is returned with no argument.

    'const' is removed from the types, including inside identifiers, and
    'const_' type prefixes (const_anyarray) are dropped; a leading const of an
    argument is recorded (isconst below).

    Parameters:
        srcdir, files: as in parse_file().

    Returns:
        A dict mapping the exported name to [return type, args, C name,
        whether the return type is const].
        args is a list of [type, name, isconst], where isconst is True if
        the argument is declared const (the data pointed to by a pointer is
        not modified); a literal number or string argument is stored as
        ['number', value]. A declaration "type pyname=cname(args);" gives
        the exported name pyname and the C name cname, and aolib_X is
        exported as X; otherwise both are the same. A later declaration with
        the same exported name replaces an earlier one.

    Raises:
        OSError: if a file cannot be read.
        Exception: if an argument has more than two words after
            normalization (i.e. cannot be split into type and name).
    """
    return parse_func_lines(files, parse_file(srcdir, files))

def parse_func_lines(files, lines):
    """parse_func() on normalized text: lines are the texts of files (names used in messages)."""
    funcs=dict()
    for fn, ln in zip(files, lines):
        ln=re.sub(r'\bconst_(?=\w)', '\x01', ln) #const_anyarray: const
        ln=re.sub(r'\bconst\s+', '\x01', ln) #mark the const qualifiers that are words
        ln=ln.replace('const','')
        ln=ln.replace('* *','**') #remove space between **
        end=0
        while True:
            funname=''
            openp=ln.find('(', end)
            if openp==-1:
                break;
            closep=ln.find(')', openp+1);
            if closep==-1: #unbalanced (. Nothing more to parse.
                break
            openp2=ln.find('(', openp+1);
            if openp2!=-1 and openp2<closep: #nested (). Skip
                closep2=ln.find(')', closep+1)
                if closep2==-1:
                    break
                end=closep2+1
                continue
            elif openp2==closep+1: #()(), e.g. function pointer type. Skip
                closep2=ln.find(')', openp2+2)
                if closep2==-1:
                    break
                end=closep2+1
                continue

            args=ln[openp+1:closep].split(',')
            if ln[openp+1:closep].strip()=='void': #no argument
                args=[]
            #Text between the previous match and '(': "... type name"
            retconst=bool(re.search(r'\x01[^ ]*\s*[^ ]*\s*$', ln[end:openp].rstrip())) #const return type
            defs=ln[end:openp].replace('\x01','').lstrip().rstrip().split(' ')
            msg=''
            if 'static' in defs or 'inline' in defs: #defined in the header: no symbol in the library
                defs=[]
            if len(defs)>=2:
                funtype=defs[-2]
                funname=defs[-1]
                name2=funname.split('=')
                funname=name2[0] #Mex name
                funname2=name2[len(name2)-1] #C name
            else:
                msg='ill function definition('+ln[end:openp]+')'
                funname=''
            funarg=list()
            for arg in args:
                arg=arg.strip()
                isconst=arg.startswith('\x01') #the data pointed to is const
                argpair=arg.replace('\x01','').split(' ')
                if len(argpair)==1:
                    if argpair[0]=='...':
                        pass #skip this parameter
                    elif argpair[0].startswith('"'): #string literal, e.g. "%s" for a format argument
                        funarg.append(['number', argpair[0]])
                    else:
                        try:
                            junk=float(argpair[0])
                            funarg.append(['number', argpair[0]])
                        except ValueError:
                            msg='ill argument:('+arg+')'
                            funname=''
                elif len(argpair)==2 :
                    m=re.fullmatch(r'(\w+)\[\d*\]', argpair[1])
                    if argpair[0]=='char' and m: #a string, e.g., const char trans[2]
                        argpair=['char*', m.group(1)]
                    funarg.append(argpair+[isconst])
                else:#failed to parse function
                    msg=fn+': ill argument:('+arg+') in '+ln[end:closep+1].strip()
                    raise(Exception(msg))
            if len(funname)>0:
                if funname==funname2 and funname.startswith('aolib_'): #aos/aolib.h: exported without the prefix
                    funname=funname[len('aolib_'):]
                funcs[funname]=[funtype, funarg, funname2, retconst]
            #else:
                #print("Skipped:", ln[end:closep], msg)
            end=closep+1;
            if end<len(ln) and (ln[end]==';' or ln[end]==' '):
                end+=1
    return funcs
            

#Type generic math routines (math/*.h) that are not exported to Python and
#Matlab, as numpy, numpy.linalg, scipy, or the language itself does the same,
#or as they manage memory or files, which the bindings do.
MATH_SKIP=set('''
    new new_do new_file mat_cast init free_content free_do ref ref_reshape refcols cols resize
    cell_cast cellnew_like cellnew_dims cellnew_same cellnew_file cellnew_same_file cellref cellreduce
    cellset celltrans cellsub cell_col 2cell 2cellref cellzero cellcp celldup celldropempty
    readdata writedata new_mmap cellnew_mmap cellnew_same_mmap read_mmap cellread_mmap spreaddata spwritedata
    show show_diag hash fft_free_plan
    sub cat dup zero zerocol cp trans set vecperm vecpermi flip unique sort
    vecsum vecdot vecnormalize_sum vecnormalize_sumabs vecmaxmin vecabsmax
    sum mean trace maxmin max min absmax sumabs sumsq sumdiffsq cellsum cellsum_each
    normalize_sum normalize_sumabs hasnan norm std randu randn scale dot wdot reldiff
    cwm cwmcol cwmrow cwdiv cwpow cwexp cwpow_thres cwlog cwlog10 clip muldiag
    add addI addcol add_relax adds cwmc cwmd
    real_to imag_to abs2_to arg_to abs_inplace abs2_inplace cp_real
    mm mm3 mulvec mulvec3 mcc imcc tmcc inv inv_inplace invspd invspd_inplace chol svd svd_cache expm gramschmidt
    linspace logspace trapz polyval polyfit interp1 interp1linear histfill
    spline_prep spline_eval spline bspline_prep bspline_eval bessik
    fftshift shift cpcorner2center corr rotvec rotvect rotcov
    fft2 fft2i fft2s fft2partial fft2sub ffttreat cell_fft2 fft1 fft1plan_r2hc
    cellnorm celldot cellcwm cellcwpow celldropzero cellreldiff cellclip cellscale cell2m
    spnew spref spdup spnew_like spnewrandu spsetnzmax sp_cast spfree_do spdisp spcheck
    spscale spscalex spscaley spcellref spcell_cast spcellscale spnewdiag spdiag spmuldiag
    spmv spmulcreal spmm mulsp spwdot spcellwdot 2sp spfull spcellfull spadd spadd_new spaddI
    sptrans spconj spmulsp spmulsp_add spcelltrans spcat spcell2sp spsum spsumabs sptrace
    spclean spdroptol spcelldroptol spdropemptycol spsort spcellsort spsym spcellsym spperm
    minsearch cellcat cellcat_to cellcat_each celladd celladdI
'''.split())

def _macro_bodies(text):
    """Return {macro name: (parameter names, body)} of the multi-line #define AOS_*_DEF macros in text."""
    out={}
    for m in re.finditer(r'#define\s+(AOS_\w+_DEF)\(([^)]*)\)[ \t]*\\\n((?:.*\\\n)*.*)', text):
        params=[p.strip() for p in m.group(2).split(',')]
        out[m.group(1)]=(params, m.group(3).replace('\\\n','\n'))
    return out

def _split_decls(body):
    """Split a macro body into declarations (at ';' outside of parentheses), with comments removed."""
    body=re.sub(r'/\*.*?\*/', ' ', body, flags=re.S)
    decls=[]; cur=''; depth=0
    for c in body:
        cur+=c
        if c=='(': depth+=1
        elif c==')': depth-=1
        elif c==';' and depth==0:
            decls.append(' '.join(cur.split())); cur=''
    return decls

def _key_arg(decl):
    """The name of the first input argument of a template declaration whose type is that of the template
    (X(...), not XR or XC, and not an output X(...)**) or an anyarray. It selects the type for a call from
    Python. None if there is none."""
    m=re.search(r'\bX\(\w+\)\s*\((.*)\)', decl)
    if not m: return None
    args=[]; cur=''; depth=0
    for c in m.group(1):
        if c==',' and depth==0:
            args.append(cur); cur=''; continue
        if c=='(': depth+=1
        elif c==')': depth-=1
        cur+=c
    args.append(cur)
    for a in args:
        a=a.strip()
        m=re.search(r'(\w+)\s*(\[[^]]*\])?$', a)
        if not m:
            continue
        name=m.group(1)
        typ=a[:m.start()]
        if '**' in typ.replace(' ', ''):
            continue #output
        if re.search(r'(?<![A-Z])X\(', typ) or re.search(r'\b(const_)?anyarray\b', typ):
            return name
    return None

def parse_math(srcdir):
    """Declarations of the type generic math routines.

    The declaration macros (#define AOS_*_DEF(X, ...)) of math/*.h are
    expanded, as the C preprocessor does, for each use in the per-type headers
    math/dmath.h, smath.h, cmath.h, zmath.h, lmath.h and imath.h (for
    example AOS_MATINTERP_DEF(AOS_CMAT,AOS_DMAT,comp,real) gives cinterp1).
    Routines in MATH_SKIP are left out.

    Parameters:
        srcdir: the MAOS source directory.

    Returns:
        (funcs, generic): funcs is as returned by parse_func(), with the
        concrete names (e.g., dinterp1log). generic maps the name without the
        type prefix (e.g., interp1log) to {'types': {prefix: concrete name},
        'key': argument name or None}, where the type of the key argument
        selects the prefix for a call (see _key_arg()).
    """
    import glob, os
    macros={}
    for fn in sorted(glob.glob(srcdir+'/math/*.h')):
        with open(fn, encoding='utf-8') as fp:
            macros.update(_macro_bodies(fp.read()))
    texts=[]; names=[]; generic={}
    for pre in ('d','s','c','z','l','i'):
        fn=f'{srcdir}/math/{pre}math.h'
        if not os.path.isfile(fn): continue
        with open(fn, encoding='utf-8') as fp: text=fp.read()
        prefixes=dict(re.findall(r'#define\s+(AOS_\w+)\(A\)\s+(\w+)##A', text))
        out=''
        for m in re.finditer(r'^(AOS_\w+_DEF)\(([^)]*)\)\s*;', text, re.M):
            name=m.group(1)
            if name not in macros: continue
            params, body=macros[name]
            values=[v.strip() for v in m.group(2).split(',')]
            for decl in _split_decls(body):
                gm=re.search(r'\bX\((\w+)\)\s*\(', decl)
                if not gm or gm.group(1) in MATH_SKIP: continue
                gname=gm.group(1)
                d=decl
                for p, v in zip(params, values):
                    if v in prefixes:
                        d=re.sub(r'\b'+p+r'\((\w+)\)', lambda mm: prefixes[v]+mm.group(1), d)
                    else:
                        d=re.sub(r'\b'+p+r'\b', v, d)
                d=re.sub(r'\b(CHECK_UNUSED_RESULT|restrict|__restrict|struct)\b', '', d)
                d=re.sub(r'\bCHECK_ARG\(\d+\)', '', d)
                out+=d+'\n'
                cname=prefixes[values[0]]+gname
                g=generic.setdefault(gname, {'types':{}, 'key':_key_arg(decl)})
                g['types'][prefixes[values[0]]]=cname
        texts.append(normalize(out)); names.append(fn)
    funcs=parse_func_lines(names, texts)
    for g in generic.values(): #only the routines that were parsed
        g['types']={p:c for p,c in g['types'].items() if c in funcs}
    generic={k:v for k,v in generic.items() if v['types']}
    return funcs, generic
