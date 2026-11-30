"""Small-circuit PBC audit with dense operators, independent of resource counts.

Used for Clifford+T and arbitrary-angle STAR equivalence checks on small circuits.
The retained identity is U = C R, with Pauli rotations in R and final readouts
C^dagger Z_q C. A common frame preserves commutation within an input T layer.
"""
import numpy as np

from .star_states import repository_angle

I = np.eye(2, dtype=complex)
X = np.array([[0,1],[1,0]], dtype=complex)
Y = np.array([[0,-1j],[1j,0]])
Z = np.diag([1,-1]).astype(complex)
H = (X+Z)/np.sqrt(2)
S = np.diag([1,1j])
T = np.diag([1,np.exp(1j*np.pi/4)])
GATES = dict(H=H,S=S,SDG=S.conj().T,X=X,Y=Y,Z=Z,T=T,W=np.exp(1j*np.pi/4)*I)
ROTATIONS = {'RX': X, 'RY': Y, 'RZ': Z}


def _rotation(pauli, theta):
    return np.cos(theta/2)*np.eye(len(pauli)) - 1j*np.sin(theta/2)*pauli


def operator(name, qubits, width, theta=None):
    if name == 'CNOT':
        c,t=qubits
        order=np.arange(2**width)
        target=order ^ (((order >> (width-1-c)) & 1) << (width-1-t))
        return np.eye(2**width,dtype=complex)[:,target]
    local = _rotation(ROTATIONS[name], theta) if name in ROTATIONS else GATES[name]
    out=np.ones((1,1),dtype=complex)
    for q in range(width):
        out=np.kron(out,local if q == qubits[0] else I)
    return out


def pauli_label(p, width):
    x=int(np.argmax(abs(p[:,0])))
    phase=p[x,0]
    labels=[]
    for q in range(width):
        bit=1 << (width-1-q)
        z=np.real(p[x ^ bit,bit]/phase) < 0
        labels.append('Y' if x & bit and z else 'X' if x & bit else 'Z' if z else 'I')
    sign=int(round(float(np.real(phase/(1j**labels.count('Y'))))))
    return ('+' if sign == 1 else '-')+''.join(labels)


def compile_layers(layers, width):
    """Compile Clifford layers and rotation layers to signed Pauli axes.

    T gates are (name, qubits); native RX/RY/RZ gates add a third argument
    theta in exp(-i theta P/2). Fold their Clifford factors into the same
    frame used to transform subsequent axes and final readouts.
    """
    dim=2**width
    frame=np.eye(dim,dtype=complex)
    rotations=np.eye(dim,dtype=complex)
    original=np.eye(dim,dtype=complex)
    labels, groups, angles=[],[],[]
    t_total = t_layers = 0
    max_commutator=0.
    for layer in layers:
        rotation_count = sum(g[0] == 'T' or g[0] in ROTATIONS for g in layer)
        if rotation_count and rotation_count != len(layer):
            raise ValueError('Cliffords and rotations must be in separate layers')
        t_count = sum(g[0] == 'T' for g in layer)
        t_layers += bool(t_count)
        t_total += t_count
        group=[]
        for name, qubits, *parameters in layer:
            gate=operator(name,qubits,width,*parameters)
            original=gate @ original
            if not rotation_count:
                frame=gate @ frame
                continue
            axis = operator('Z' if name == 'T' else name[1], qubits, width)
            p = frame.conj().T @ axis @ frame
            theta = np.pi/4
            if name in ROTATIONS:
                theta, = parameters
                residual = -2*float(repository_angle(theta))
                turns = round((theta - residual)/(np.pi/2))
                if turns:
                    frame = _rotation(axis, turns*np.pi/2) @ frame
                    theta -= turns*np.pi/2
            if theta != 0:
                rotations = _rotation(p, theta) @ rotations
                group.append(p)
                labels.append(pauli_label(p,width))
                angles.append(theta)
        if group:
            for i,p in enumerate(group):
                for q in group[:i]:
                    max_commutator=max(max_commutator,float(np.linalg.norm(p@q-q@p)))
            groups.append(len(group))
    compiled=frame @ rotations
    phase=np.vdot(compiled,original)
    phase=phase/abs(phase)
    error=float(np.linalg.norm(original-phase*compiled,ord=2))
    finals=[]
    for q in range(width):
        z=operator('Z', (q,), width)
        finals.append(frame.conj().T @ z @ frame)
    return dict(unitary_error=error,max_within_layer_commutator=max_commutator,
                T_total=t_total,T_layers=t_layers,layer_widths=groups,
                axes=labels,angles=angles,final_axes=[pauli_label(p,width) for p in finals],
                original=original,rotations=rotations,final_operators=finals)


def native_quops_layers(width, ensemble, seed):
    """Sample the same native QUOPS circuit for STAR and Clifford+T compilation."""
    from .quops import layers as layer_count, random_pairing
    rng=np.random.default_rng(seed)
    for index in range(layer_count(width,ensemble)):
        if index % 2:
            yield [('CNOT',(int(c),int(t))) for c,t in random_pairing(width,rng)]
        else:
            yield [('R'+rng.choice(list('XYZ')), (q,), float(rng.uniform(0,2*np.pi))) for q in range(width)]


def synthesized_quops_layers(width, ensemble, seed, tolerance=.05):
    """Actual gridsynth words, preserving simultaneous T layers across wires."""
    import mpmath
    from pygridsynth import gridsynth_gates
    mpmath.mp.dps=50
    result=[]
    for layer in native_quops_layers(width,ensemble,seed):
        if layer[0][0] == 'CNOT':
            result.append(layer)
            continue
        streams=[]
        for name, _, theta in layer:
            axis=name[1]
            word=list(reversed(str(gridsynth_gates(mpmath.mpf(theta),mpmath.mpf(tolerance)))))
            before={'Z':[],'X':['H'],'Y':['SDG','H']}[axis]
            after={'Z':[],'X':['H'],'Y':['H','S']}[axis]
            streams.append(before+word+after)
        positions=[0]*width
        while any(positions[q] < len(streams[q]) for q in range(width)):
            cliffords,ts=[],[]
            for q in range(width):
                while positions[q] < len(streams[q]) and streams[q][positions[q]] != 'T':
                    cliffords.append((streams[q][positions[q]],(q,)))
                    positions[q]+=1
                if positions[q] < len(streams[q]):
                    ts.append(('T',(q,)))
                    positions[q]+=1
            if cliffords:
                result.append(cliffords)
            if ts:
                result.append(ts)
    return result
