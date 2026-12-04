#!/usr/bin/env python
'''
int1e_grids reads no grid coordinates beyond the last point it is given.

Callers append the coordinates of the grids to env, so they often are the
last entries of the array. Here they end a memory page whose successor cannot
be accessed: a read of a coordinate past the last point is a segmentation
fault there, where it would go unnoticed in ordinary memory. Each number of
grids is evaluated in a child process, and its integrals are compared with
those of the same points followed by ordinary memory.
'''

import os
import sys
import mmap
import ctypes
import numpy

_cint = numpy.ctypeslib.load_library('libcint', os.path.abspath(os.path.join(__file__, '../../build')))
_cint.CINTgto_norm.restype = ctypes.c_double
_libc = ctypes.CDLL(None, use_errno=True)

NGRIDS = 11
PTR_GRIDS = 12
PTR_ENV_START = 20
ATM_SLOTS = 6
BAS_SLOTS = 8
ANG_OF = 1
NPRIM_OF = 2
NCTR_OF = 3
PTR_EXP = 5
PTR_COEFF = 6
PROT_NONE = 0

def make_env(shells, grids):
    '''shells: list of (l, exponent) of primitive shells on one center at the
    origin. The coordinates of the grids are the last entries of env.'''
    atm = numpy.zeros((1, ATM_SLOTS), dtype=numpy.int32)
    atm[0,0] = 1
    atm[0,1] = PTR_ENV_START
    bas = numpy.zeros((len(shells), BAS_SLOTS), dtype=numpy.int32)
    env = numpy.zeros(PTR_ENV_START + 3 + 2*len(shells))
    off = PTR_ENV_START + 3
    for i, (l, a) in enumerate(shells):
        env[off] = a
        env[off+1] = _cint.CINTgto_norm(ctypes.c_int(l), ctypes.c_double(a))
        bas[i,ANG_OF] = l
        bas[i,NPRIM_OF] = 1
        bas[i,NCTR_OF] = 1
        bas[i,PTR_EXP] = off
        bas[i,PTR_COEFF] = off + 1
        off += 2
    env[NGRIDS] = len(grids)
    env[PTR_GRIDS] = env.size
    return atm, bas, numpy.append(env, grids.ravel())

def at_end_of_page(env):
    '''A copy of env that ends a page whose successor cannot be accessed'''
    pagesize = mmap.PAGESIZE
    npages = (env.nbytes + pagesize - 1) // pagesize
    mem = mmap.mmap(-1, (npages + 1) * pagesize)
    address = ctypes.addressof(ctypes.c_char.from_buffer(mem))
    if _libc.mprotect(ctypes.c_void_p(address + npages * pagesize),
                      ctypes.c_size_t(pagesize), ctypes.c_int(PROT_NONE)) != 0:
        raise OSError(ctypes.get_errno(), 'mprotect failed')
    copy = numpy.frombuffer(mem, dtype=numpy.double, count=env.size,
                            offset=npages * pagesize - env.nbytes)
    copy[:] = env
    return copy

def eval_grids(shls, atm, bas, env):
    ngrids = int(env[NGRIDS])
    nf = (2 * bas[shls[0],ANG_OF] + 1) * (2 * bas[shls[1],ANG_OF] + 1)
    buf = numpy.zeros(nf * ngrids)
    c_shls = (ctypes.c_int * 4)(shls[0], shls[1], 0, ngrids)
    _cint.int1e_grids_sph(buf.ctypes.data_as(ctypes.c_void_p), ctypes.c_void_p(), c_shls,
                          atm.ctypes.data_as(ctypes.c_void_p), ctypes.c_int(atm.shape[0]),
                          bas.ctypes.data_as(ctypes.c_void_p), ctypes.c_int(bas.shape[0]),
                          env.ctypes.data_as(ctypes.c_void_p), ctypes.c_void_p(),
                          ctypes.c_void_p())
    return buf

def check(shells, shls, ngrids):
    grids = numpy.random.random((ngrids, 3)) * 4 - 2
    atm, bas, env = make_env(shells, grids)
    ref = eval_grids(shls, atm, bas, numpy.append(env, numpy.zeros(64)))
    assert abs(ref).max() > 0
    env = at_end_of_page(env)
    pid = os.fork()
    if pid == 0:
        val = eval_grids(shls, atm, bas, env)
        os._exit(0 if abs(val - ref).max() < 1e-13 else 1)
    status = os.waitpid(pid, 0)[1]
    if os.WIFSIGNALED(status):
        print('FAILED int1e_grids shls %s, %d grids: signal %d on reading past the last point'
              % (shls, ngrids, os.WTERMSIG(status)))
    elif os.WEXITSTATUS(status) != 0:
        print('FAILED int1e_grids shls %s, %d grids: the integrals differ' % (shls, ngrids))
    return status != 0

numpy.random.seed(1)
shells = [(0, 1.3), (1, .9), (2, .7)]
failed = False
# every remainder of the SIMD width, in one block of grids and in several
for ngrids in list(range(1, 18)) + list(range(200, 218)):
    for shls in ((0, 0), (0, 1), (1, 2), (2, 2)):
        failed |= check(shells, shls, ngrids)

if failed:
    sys.exit(1)
print('pass')
