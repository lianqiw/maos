#!/usr/bin/env python3
"""Generate mex/aolib.c, the Matlab MEX gateway of the aolib functions.

Usage:
    lib2mex.py [srcdir output]

    srcdir: MAOS source tree (the directory containing maos/, aos/, mex/).
    output: file to write.
    Without arguments, srcdir is the parent directory of this script and the
    output is aolib.c in the current directory.

    The build runs it from the mex build directory (mex/Makefile.am) as
        scripts/lib2mex.py $(SRC_DIR) aolib.c

Inputs:
    The functions to export are those of aos/*.h (functions named aolib_X in
    aos/aolib.h are exported as X) and the type generic math routines of
    math/*.h except maos_parse.MATH_SKIP, the same as for Python (lib2py.py),
    parsed with maos_parse.py. Functions with an argument or return type that
    has no Matlab conversion in handle_type() are skipped. Struct definitions
    are also parsed from aos/*.h, sys/scheduler_client.h, maos/parms.h and
    maos/types.h, but are currently not used.

Output:
    C source that includes interface.h and defines, for each function,
    <name>_mex(nlhs, plhs, nrhs, prhs) which converts the Matlab inputs with
    mx2* helpers, calls the C function, converts the result and any
    pointer-to-pointer (type**) or double* outputs to plhs[] (C return value
    first), and frees temporaries. It also defines print_usage() and
    mexFunction(), which dispatches on the first (string) argument, so the
    Matlab call is aolib('name', args...). The file is written only after it
    has been generated completely.

Skipped functions are listed on stderr when the environment variable
LIB2MEX_VERBOSE is set.
"""

from __future__ import print_function
import sys,os.path,re
import io
import glob
import maos_parse
from pathlib import Path
if len(sys.argv)==3:
    srcdir=sys.argv[1]
    fnout=sys.argv[2]
elif len(sys.argv)==1:
    srcdir=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    fnout='aolib.c'
else:
    print('Usage: '+sys.argv[0]+' [srcdir output]', file=sys.stderr)
    sys.exit(0 if len(sys.argv)==2 and sys.argv[1] in ('-h','--help') else 1)
if not os.path.isdir(srcdir+'/maos/'):
    sys.exit('lib2mex.py: '+srcdir+' is not the maos source dir (no maos/ subdirectory)')
simu_all=list()
libheaders=sorted(glob.glob(srcdir+'/aos/*.h'))
headerlist=libheaders+[srcdir+'/sys/scheduler_client.h', srcdir+'/maos/parms.h', srcdir+'/maos/types.h']
structs=maos_parse.parse_structs('', headerlist)
funcs=maos_parse.parse_func('', libheaders)
for name, val in maos_parse.parse_math(srcdir)[0].items(): #the aos functions take precedence
    funcs.setdefault(name, val)

fpout=io.StringIO() #written to fnout at the end, so a failure leaves no partial file
print('#ifdef __INTEL_COMPILER\n#undef _GNU_SOURCE\n#endif\n#include "interface.h"\n', file=fpout)
def handle_type(argtype):
    """Return the conversion functions for a C type.

    Parameters:
        argtype: C type as returned by maos_parse.parse_func (e.g. "dmat*").

    Returns:
        (mx2c, c2mx, free_c): names of the function converting an mxArray to
        the C type (empty for an output argument, i.e. type** or double*),
        the function converting the C value to an mxArray, and the function
        freeing the C value (empty if nothing to free). 'unknown' marks a
        missing conversion.
    """
    if argtype=='anyarray': #any array or cell array
        argtype='cell*'
    elif argtype=='panyarray':
        argtype='cell**'
    if argtype=='dmat*':
        mx2c='mx2d'
        c2mx='any2mx'
        free_c='dfree'
    elif argtype=='cmat*':
        mx2c='mx2c'
        c2mx='any2mx'
        free_c='cfree'
    elif argtype=='lmat*':
        mx2c='mx2l'
        c2mx='any2mx'
        free_c='lfree'
    elif argtype=='dsp*':
        mx2c='mx2dsp'
        c2mx='dsp2mx'
        free_c='dspfree'
    elif argtype=='loc_t*':
        mx2c='mx2loc'
        c2mx='loc2mx'
        free_c='locfree'
    elif argtype=='int' or argtype=='long' or argtype=='double' or argtype=='real' or argtype=='float':
        mx2c='('+argtype+')mxGetScalar'
        c2mx='mxCreateDoubleScalar'
        free_c=''
    elif argtype=='char*':
        mx2c='mx2str'
        c2mx='str2mx'
        free_c='free'
    elif argtype=='dcell*':
        mx2c='mx2dcell'
        c2mx='any2mx'
        free_c='cellfree'
    elif argtype=='ccell*':
        mx2c='mx2ccell'
        c2mx='any2mx'
        free_c='cellfree'
    elif argtype=='lcell*':
        mx2c='mx2lcell'
        c2mx='any2mx'
        free_c='cellfree'
    elif argtype=='loccell*':
        mx2c='mx2loccell'
        c2mx='any2mx'
        free_c='cellfree'
    elif argtype=='dspcell*':
        mx2c='mx2dspcell'
        c2mx='any2mx'
        free_c='cellfree'
    elif argtype=='cell*':
        mx2c='mx2cell'
        c2mx='any2mx'
        free_c='cellfree'
    elif argtype[-2:]=='**' and argtype[:-2] in ('dmat','cmat','lmat','imat','loc_t','dsp','cell','dcell','ccell','lcell','loccell','dspcell','dccell'): #output
        mx2c=''
        c2mx='any2mx'
        free_c='cellfree'
    elif argtype=='double*': #output a double (not for vector input)
        mx2c=''
        c2mx='mxCreateDoubleScalar'
        free_c=''
    elif argtype=='rand_t*':
        mx2c='mx2rand'
        c2mx=''
        free_c='free'
    elif argtype=='kalman_t*':
        mx2c='mx2kalman'
        c2mx='kalman2mx'
        free_c='kalman_free'
    elif argtype=='cn2est_t*':
        mx2c='unknown'
        c2mx='cn2est2mx'
        free_c='cn2est_free'
    elif argtype=='dtf_t*':
        mx2c='unknown'
        c2mx='dtf2mx'
        free_c='dtf_free'
    else:
        mx2c='unknown'
        c2mx='unknown'
        free_c=''
    return (mx2c, c2mx,free_c)
def fixed_array(arg):
    '''(name, n) if arg is a fixed size array of numbers (real x[3]), else None.'''
    m=re.fullmatch(r'(\w+)\[(\d+)\]', arg[1])
    return (m.group(1), int(m.group(2))) if m and arg[0] in ('real', 'double', 'float') else None
funcalls=list() #usage lines for print_usage()
exported=list() #names of the exported functions
for funname in funcs: #loop over functions
    funtype=funcs[funname][0]
    funargs=funcs[funname][1]
    funname2=funcs[funname][2]
    #skip functions with a type that has no Matlab conversion, or without arguments
    unknown=[a[0] for a in funargs if a[0]!='number' and not fixed_array(a) and 'unknown' in handle_type(a[0])[:2]]
    if funname in ('rand_new', 'rand_free'): #Matlab makes the random stream from a seed in each call (mx2rand)
        unknown.append('rand_t*')
    if funtype!='void' and (handle_type(funtype)[1]=='unknown' or (len(funcs[funname])>3 and funcs[funname][3] and funtype[-1]=='*')):
        unknown.append(funtype) #a const pointer return is not owned by the caller and must not be freed
    if unknown or not funargs:
        if os.environ.get('LIB2MEX_VERBOSE'):
            print('lib2mex.py: skip '+funname+(' (no conversion for '+', '.join(unknown)+')' if unknown else ''), file=sys.stderr)
        continue
    exported.append(funname)
#    print (funname, funtype,funargs)
    nargs=len(funargs)
    fundef=''
    fundef_free=''
    pointer_output=''
    funout=''
    fixed_out=set() #fixed size output arrays (passed to C without &)
    if funtype=='void':
        pointer_output_count=0
    else:
        pointer_output_count=1
        funout+='out,'

    #handle Input Arguments 
    count=0
    for arg in funargs: #get data from matlab
        if arg[0] in ('anyarray', 'panyarray'): #declare as cell (passed to the transparent union)
            arg[0]='cell*' if arg[0]=='anyarray' else 'cell**'
        argtype=arg[0]
        argname=arg[1]
        if argtype=='number': #literal number: passed to C, not taken from Matlab
            nargs-=1
            continue
        fixed=fixed_array(arg)
        if fixed: #fixed size array of numbers: input if const, otherwise output
            name, nel=fixed
            arg[1]=name
            if len(arg)>2 and arg[2]: #input
                fundef+=f'    {argtype} {name}[{nel}];\n'
                fundef+=f'    if(mxGetNumberOfElements(prhs[{count}])!={nel}) mexErrMsgTxt("{name}: expect {nel} numbers.");\n'
                fundef+=f'    for(int i_=0; i_<{nel}; i_++) {name}[i_]=({argtype})mxGetPr(prhs[{count}])[i_];\n'
                count=count+1
            else: #output
                fundef+=f'    {argtype} {name}[{nel}]={{0}};\n'
                pointer_output+=f'    plhs[{pointer_output_count}]=mxCreateDoubleMatrix({nel},1,mxREAL);\n'
                pointer_output+=f'    for(int i_=0; i_<{nel}; i_++) mxGetPr(plhs[{pointer_output_count}])[i_]={name}[i_];\n'
                funout+=name+','
                pointer_output_count+=1
                nargs-=1
                arg[1]='&'+name #not a Matlab input (see funcall below)
                fixed_out.add(name) #the C call takes the array, not its address
            continue
        mx2c, c2mx, free_c=handle_type(argtype)
        if mx2c=='unknown':
            print('lib2mex.py: warning: no Matlab conversion for argument '+argtype+' '+argname+' of '+funname, file=sys.stderr)
        if len(mx2c)>0: #input argument
            fundef+='    '+argtype+' '+argname+'='+mx2c+'(prhs['+str(count)+']);\n' #input from matlab
            count=count+1
        else: #output argument
            fundef+='    '+argtype[0:-1]+' '+argname+'=0;\n' #output
            arg[1]='&'+argname #pass by address in the C call below
            pointer_output+='    plhs['+str(pointer_output_count)+']='+c2mx+'('+argname+');\n'
            funout+=argname+','
            pointer_output_count+=1
            nargs-=1;
        if len(free_c)>0:
            fundef_free+='    '+free_c+'('+argname+');\n'

    #Call the C function
    if funtype=='void':
        fundef+='    '+funname2+"("
    else:
        fundef+='    '+funtype+' '+funname+'_out='+funname2+"("
    for arg in funargs:
        argname=arg[1]
        if argname[0]=='&' and argname[1:] in fixed_out:
            argname=argname[1:]
        fundef+=argname+","
    fundef=fundef[0:-1]+');\n'
    mx2c, c2mx, free_c=handle_type(funtype)
    if funtype!='void' and c2mx=='unknown':
        print('lib2mex.py: warning: no Matlab conversion for return type '+funtype+' of '+funname, file=sys.stderr)
    if funtype !='void':
        fundef+='    plhs[0]='+c2mx+'('+funname+'_out);\n'
    else:
        fundef+='    (void)plhs;\n'
    if len(pointer_output)>0:
        fundef+=pointer_output
    if len(free_c)>0:
        fundef+='    '+free_c+'('+funname+'_out);\n'
    fundef+=fundef_free
    fundef+='}'
    fundef0='void '+funname+'_mex(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]){\n'
    fundef0+='    (void)nlhs;\n';
    fundef0+='    if(nrhs!='+str(nargs)+') {\n'
    funcall="    printf(\""
    if len(funout)>0:
        funcall+="["+funout[0:-1]+"]="

    funcall+="aolib('"+funname+"',"
    for arg in funargs: #Matlab inputs only: skip outputs (&name) and literal numbers
        argname=arg[1]
        if argname[0]!='&' and arg[0]!='number':
            funcall+=argname+","
    funcall=funcall[0:-1]+")\\n\");\n"  
    funcalls.append(funcall);
    fundef0+="    "+funcall;
    fundef0+='        mexErrMsgTxt(\"Expect '+str(nargs)+' arguments.");\n    }\n'
    fundef=fundef0+fundef
    print(fundef, file=fpout)

print("void print_usage(){\n    printf(\"Usage:\\n\");", file=fpout)
funcalls.sort()
print('\n'.join(funcalls), file=fpout)
print("}", file=fpout)
print('''void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]){
    if(nrhs<1){
	print_usage();
        return;
    }
    char *cmd=mxArrayToString(prhs[0]);\n    ''',end="", file=fpout)
for funname in exported:
    print("if(!strcmp(cmd, \""+funname+"\")) "+funname+"_mex(nlhs, plhs, nrhs-1, prhs+1);\n    else ", end="",file=fpout)
print("print_usage();", file=fpout)
print("}\n", file=fpout)
with open(fnout, 'w', encoding='utf-8', newline='\n') as fp:
    fp.write(fpout.getvalue())
fpout.close()
