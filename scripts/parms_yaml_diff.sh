#!/bin/bash
#Show the differences between two maos parameter YAML files (maos_done.yaml),
#one line per differing value with its full key (e.g., powfs[0].dtrat).
#
#Usage: parms_yaml_diff.sh [-f] A B
#  A, B: YAML files, or maos output folders (maos_done.yaml or
#        maos_recent.yaml is used), or folders of *.yaml files (files with the
#        same name are compared).
#  -f:   print values in full instead of shortening long ones.
#
#The YAML is the format written by maos (maos/parms_yaml.c): block mappings
#indented by 2, lists of structs as "- #index", other values on one line. It is
#parsed without a YAML library. The exit code is 1 if there are differences.
full=0
if [ "$1" = "-f" ];then full=1; shift; fi
if [ $# -ne 2 ];then
	sed -n '2,13p' "$0" | sed 's/^#//'
	exit 2
fi
exec python3 - "$full" "$1" "$2" <<'EOF'
import sys, os, re
full=sys.argv[1]=='1'

def resolve(p):
    """Return the YAML file of p (a file or a maos output folder), or None."""
    if os.path.isfile(p):
        return p
    for fn in ('maos_done.yaml', 'maos_recent.yaml'):
        if os.path.isfile(os.path.join(p, fn)):
            return os.path.join(p, fn)
    return None

def parse(fn):
    """Return an ordered dict of full key -> value string."""
    out={}
    stack=[]#(indent, key) of the open mappings and lists
    for line in open(fn):
        line=line.rstrip('\n')
        if not line.strip() or line.lstrip().startswith('#'):
            continue
        ind=len(line)-len(line.lstrip(' '))
        text=line.strip()
        while stack and stack[-1][0]>=ind:
            stack.pop()
        m=re.match(r'-\s*#\s*(\d+)$', text)
        if m:#list item: "- #i"
            stack.append((ind, '[%s]'%m.group(1)))
            continue
        key, sep, val=text.partition(':')
        if not sep:
            continue
        val=val.strip()
        if val=='':#nested mapping or list follows
            stack.append((ind, key))
            continue
        path=''
        for _, k in stack:
            path+=k if k.startswith('[') else ('.'+k if path else k)
        path+=('.'+key if path else key)
        out[path]=val
    return out

def short(v):
    return v if full or len(v)<=80 else v[:60]+' ... ('+str(len(v))+' chars)'

def compare(fa, fb, label=None):
    a=parse(fa); b=parse(fb)
    lines=[]
    for k in a:
        if k not in b:
            lines.append('- %s: %s'%(k, short(a[k])))
        elif a[k]!=b[k]:
            lines.append('  %s: %s -> %s'%(k, short(a[k]), short(b[k])))
    for k in b:
        if k not in a:
            lines.append('+ %s: %s'%(k, short(b[k])))
    if lines and label:
        print('== '+label)
    for l in lines:
        print(l)
    return len(lines)>0

A, B=sys.argv[2], sys.argv[3]
fa, fb=resolve(A), resolve(B)
ndiff=0
if fa and fb:
    ndiff=compare(fa, fb)
elif os.path.isdir(A) and os.path.isdir(B):#folders of yaml files
    names=sorted(set(f for f in os.listdir(A) if f.endswith('.yaml'))|set(f for f in os.listdir(B) if f.endswith('.yaml')))
    for n in names:
        pa, pb=os.path.join(A, n), os.path.join(B, n)
        if not os.path.isfile(pa) or not os.path.isfile(pb):
            print('== %s: only in %s'%(n, B if os.path.isfile(pb) else A))
            ndiff+=1
        else:
            ndiff+=compare(pa, pb, n)
else:
    sys.exit('parms_yaml_diff.sh: cannot find the YAML of %s or %s'%(A, B))
sys.exit(1 if ndiff else 0)
EOF
