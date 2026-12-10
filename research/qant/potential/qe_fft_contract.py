"""Python witness for QE cft_1z length-90 active samples; not a Fortran backend."""
import numpy as np
from dft90_native16 import transform90


def cft_1z90(c,nsl,nz,ldz,isign,cout,op,batch_rows=512):
    if nz!=90 or ldz<nz or nsl<0 or isign==0 or batch_rows<=0:
        raise ValueError('unsupported cft_1z parameters')
    if (c.ndim!=1 or cout.ndim!=1 or c.size<nsl*ldz or cout.size<nsl*ldz
            or not np.iscomplexobj(c) or not np.iscomplexobj(cout)
            or np.shares_memory(c,cout)):
        raise ValueError('separate flat complex buffers required')
    a=c[:nsl*ldz].reshape(nsl,ldz)
    b=cout[:nsl*ldz].reshape(nsl,ldz)
    for i in range(0,nsl,batch_rows):
        block=a[i:i+batch_rows,:nz]
        if isign<0:
            y=transform90(block,op,'prime9')/nz
        else:
            y=transform90(block.conj(),op,'prime9').conj()
        b[i:i+batch_rows,:nz]=y
