#!/usr/bin/env python3
"""Array types that carry the MAOS header, returned by readbin.py and libaos.py.

MAOS arrays have a header (keywords) such as ``dx=1/64;dt=0.002`` or the FITS
cards of a .fits file. The data is returned as
    - aoarray: numpy.ndarray subclass (dense arrays, and object arrays for cells)
    - aosparse: scipy.sparse.csr_array subclass (sparse matrices)
with
    - ``header``: the header string (as the C code has it; empty if none).
    - ``keys``: dict of the key=value entries of the header (read only).
    - each key as an attribute (e.g., ``psf.wvl``) unless it is the name of
      an attribute (e.g., ``shape``); use ``keys['sim.dt']`` for keys that are
      not identifiers.
A key is found regardless of case (``psf.WVL``, ``keys['WVL']``), like in C
and as FITS keys are upper case.

The header is parsed like search_keyword() in sys/readstr.c: entries are
separated by newline or ';', the value ends at ' /' (FITS comment), FITS string
quotes are removed, and integer and floating point values are converted to
int and float. The first of duplicate keys is used. Text without '=' (e.g.,
FITS COMMENT) is not a key.

The header is kept in views, slices, and results of arithmetic (as for numpy
subclasses), and in pickling and x.copy(). It is lost in functions that return
plain arrays, such as np.copy(x) and np.asarray(x). Reductions to a single value
(e.g., x.sum()) return a numpy scalar. To change the header, set ``header``;
setting a key as an attribute is an error, as it would not change the header.

Requirements: numpy, scipy.
"""
import re
import numpy as np
import scipy.sparse as sp

__all__=['aoarray', 'aosparse', 'keydict', 'header2str', 'parse_header']

def header2str(header):
    '''Convert a header to a string, or '' if None or empty.

    The header may be a string, bytes, a list or array of lines (joined by
    newline), or a dict (key=value lines, with COMMENT and HISTORY values as
    plain lines).
    '''
    if header is None:
        return ''
    if isinstance(header, dict):
        header='\n'.join(str(val) if key in ('COMMENT', 'HISTORY') else f'{key}={val}' for key, val in header.items())
    elif isinstance(header, (np.ndarray, list, tuple)):
        header='\n'.join(str(line) for line in np.ravel(np.asarray(header, dtype=object)))
    elif isinstance(header, bytes):
        header=header.decode('utf-8', errors='replace')
    else:
        header=str(header)
    return header

_re_int=re.compile(r'[+-]?\d+$')
_re_comment=re.compile(r'\s/') #FITS comment after the value

def _convert(val):
    '''Convert a header value to int, float, or a string without FITS quotes.'''
    val=_re_comment.split(val.strip(), maxsplit=1)[0].strip()
    if len(val)>1 and val[0]=="'" and val[-1]=="'": #FITS string
        return val[1:-1].replace("''", "'").rstrip()
    if _re_int.match(val):
        return int(val)
    try:
        return float(val)
    except ValueError:
        return val

class keydict(dict):
    '''dict of header keys that also finds a key regardless of case (exact match first).'''
    def _key(self, key):
        if dict.__contains__(self, key) or not isinstance(key, str):
            return key
        lkey=key.lower()
        return next((k for k in self if k.lower()==lkey), key)
    def __getitem__(self, key):
        return dict.__getitem__(self, self._key(key))
    def __contains__(self, key):
        return dict.__contains__(self, self._key(key))
    def get(self, key, default=None):
        return dict.get(self, self._key(key), default)

def parse_header(header):
    '''Parse the key=value entries of a header (see the module documentation).

    Args:
        header: anything accepted by header2str().

    Returns:
        keydict of key: value (int, float, or str), in the order of the header.
    '''
    keys=keydict()
    for item in re.split('[;\n]', header2str(header)):
        key, eq, val=item.partition('=')
        key=key.strip()
        if eq and key and not any(c.isspace() for c in key) and key not in keys:
            keys[key]=_convert(val)
    return keys

class _header_mixin:
    '''The header, its keys, and attribute access to the keys.'''
    @property
    def header(self):
        '''The header string (empty if none).'''
        return self.__dict__.get('_header', '')
    @header.setter
    def header(self, header):
        self.__dict__['_header']=header2str(header)
        self.__dict__.pop('_keys', None)
    @property
    def keys(self):
        '''dict of the key=value entries of the header (do not modify; set header instead).'''
        keys=self.__dict__.get('_keys')
        if keys is None:
            keys=parse_header(self.header)
            self.__dict__['_keys']=keys
        return keys
    def __getattr__(self, name): #only called when there is no attribute of the name
        if not name.startswith('_') and name in self.keys:
            return self.keys[name]
        raise AttributeError(f"'{type(self).__name__}' object has no attribute or header key '{name}'")
    def __setattr__(self, name, value):
        if (not name.startswith('_') and name not in self.__dict__ and not hasattr(type(self), name)
            and name in self.keys):
            raise AttributeError(f"'{name}' is a key of the header. Set header to change it.")
        super().__setattr__(name, value)

class aoarray(_header_mixin, np.ndarray):
    '''numpy.ndarray with a MAOS header (see the module documentation).

    Args:
        data: anything accepted by numpy.asanyarray (not copied if possible).
        header: the header (see header2str()). None: keep the header of data
            if it has one.
    '''
    def __new__(cls, data, header=None):
        obj=np.asanyarray(data).view(cls)
        if header is not None:
            obj.header=header
        return obj
    def __array_finalize__(self, obj): #called for views, slices, and new arrays from obj
        if obj is not None:
            self.__dict__.update(getattr(obj, '__dict__', {}))
    def __array_wrap__(self, arr, context=None, return_scalar=False):
        if return_scalar or arr.ndim==0: #a single value is a scalar, as for ndarray
            return arr[()]
        return super().__array_wrap__(arr, context)
    def __reduce__(self): #pickle the header with the data
        fun, args, state=super().__reduce__()
        return fun, args, (state, dict(self.__dict__))
    def __setstate__(self, state):
        if isinstance(state, tuple) and len(state)==2 and isinstance(state[1], dict):
            super().__setstate__(state[0])
            self.__dict__.update(state[1])
        else:
            super().__setstate__(state)

class aosparse(_header_mixin, sp.csr_array):
    '''scipy.sparse.csr_array with a MAOS header (see the module documentation).

    Takes the arguments of csr_array, and header (see header2str()). If header
    is None, the header of the first argument is kept if it has one. Results of
    sparse operations are plain csr_array without header.
    '''
    def __init__(self, arg1, *args, header=None, **kwargs):
        super().__init__(arg1, *args, **kwargs)
        self.header=header if header is not None else getattr(arg1, 'header', None)
    def copy(self):
        res=super().copy()
        res.header=self.header
        return res
