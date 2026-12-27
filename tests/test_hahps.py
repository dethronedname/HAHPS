import unittest
from fractions import Fraction
import numpy as np
from scipy.linalg import expm
from hahps.algebra import C, ONE, W0, W1
from hahps.program import Candidate, trees, enumerate_candidates, normalize, canonical, identity, word
from hahps.model import Chain, Reference
from hahps.engine import integrate, Prepared, Counters, ForceCache, processor_word
from hahps.search import RandomWithoutReplacement, Evolution, ExternalAI, anytime_trace

class TestHAHPS(unittest.TestCase):
    def test_exact_algebra(self):
        self.assertEqual(C(0,1)*C(0,1)*C(0,1),C(2))
        self.assertEqual(2*W1+W0,ONE)
        self.assertEqual(2*W1*W1*W1+W0*W0*W0,C())

    def test_derivatives(self):
        m=Chain(3); q=m.q0; v=np.arange(m.d)/m.d-.4; eps=1e-6
        for k in range(3):
            numerical=np.array([(m.potential(k,q+eps*z)-m.potential(k,q-eps*z))/(2*eps) for z in np.eye(m.d)])
            np.testing.assert_allclose(numerical,m.gradient(k,q),rtol=2e-7,atol=3e-9)
            np.testing.assert_allclose((m.gradient(k,q+eps*v)-m.gradient(k,q-eps*v))/(2*eps),m.hvp(k,q,v),rtol=2e-7,atol=3e-9)

    def test_reference_flow(self):
        m=Chain(5); r=Reference(m,'b4sfull',(0,1))
        self.assertTrue(all(len(b[0])<=12 for b in r.blocks))
        K=np.column_stack([r.gradient(z) for z in np.eye(m.d)])
        L=np.block([[np.zeros_like(K),np.diag(1/m.mass)],[-K,np.zeros_like(K)]])
        q=m.q0.copy(); p=m.p0.copy()
        for ix,B,D,E,F in r.flow_matrices(.13):
            x=q[ix].copy();y=p[ix].copy();q[ix]=B@x+D@y;p[ix]=E@x+F@y
        np.testing.assert_allclose(np.r_[q,p],expm(.13*L)@np.r_[m.q0,m.p0],atol=3e-14)

    def test_space_and_consistency(self):
        cs=list(enumerate_candidates());self.assertEqual(len(cs),3888);self.assertEqual(len(list(trees())),12)
        # All words must be palindromic and integrate exactly one unit of the original H.
        for c in cs:
            ops=normalize(word(c)); self.assertEqual(ops,tuple(reversed(ops)))
            a=sum((v for k,v in ops if k=='A'),C())
            kicks=[sum((v[j] for k,v in ops if k=='K'),C()) for j in range(4)]
            self.assertEqual(a,ONE);self.assertEqual(kicks[:3],[ONE]*3)
            self.assertEqual(kicks[3],C() if c.reference=='zero' else -ONE)

    def test_literal_fusion_equivalence(self):
        m=Chain(4)
        cs=list(enumerate_candidates())
        for i in (0,3,58,341,530,1061,2001,3887):
            a=integrate(m,cs[i],.025,.2,.2,literal=True)
            b=integrate(m,cs[i],.025,.2,.2)
            np.testing.assert_allclose(a['states'],b['states'],rtol=2e-12,atol=2e-12)

    def test_reference_identity_survives_kick_fusion(self):
        a=Candidate('b2sfull',(0,),('A',('R1','R2')),1,2)
        b=Candidate('b2sfull',(1,),('A',('R1','R2')),1,2)
        self.assertEqual(normalize(word(a)),normalize(word(b)))
        self.assertNotEqual(identity(a),identity(b))
        a=Candidate('zero',(0,),('A',('R1','R2')),1,2)
        b=Candidate('zero',(1,),('A',('R1','R2')),1,2)
        self.assertEqual(identity(a),identity(b))

    def test_orders_known_methods(self):
        m=Chain(2,nonlinear=False); K=m.hessian0((0,1,2))
        Z=np.zeros_like(K);L=np.block([[Z,np.diag(1/m.mass)],[-K,Z]])
        exact=expm(.4*L)@np.r_[m.q0,m.p0]
        slopes={}
        for method in ('verlet','yoshida4','chin4a','sc05','p2','p4'):
            errors=[]
            for h in (.025,.0125,.00625):
                z=integrate(m,method,h,.4,.2)['states'][-1]
                errors.append(float(np.linalg.norm(z-exact)))
            order=float(np.log2(errors[-2]/errors[-1]));slopes[method]=order
            target=2 if method=='verlet' else 4
            self.assertGreater(order,target-.2)
            # SC05's harmonic phase optimization can superconverge; generic order is tested below.
            if method not in ('sc05','p2','p4'): self.assertLess(order,target+.2)
        print('KNOWN_METHOD_CONVERGENCE',slopes,flush=True)

        m=Chain(2);m.q0*=3
        from scipy.integrate import solve_ivp
        exact=solve_ivp(m.rhs,(0,.4),np.r_[m.q0,m.p0],method='DOP853',rtol=2e-13,atol=2e-15,max_step=.002).y[:,-1]
        slopes={}
        for method in ('verlet','yoshida4','chin4a','sc05','p2','p4'):
            errors=[np.linalg.norm(integrate(m,method,h,.4,.2)['states'][-1]-exact) for h in (.0125,.00625,.003125)]
            order=float(np.log2(errors[-2]/errors[-1])); slopes[method]=order
            target=2 if method=='verlet' else 4
            self.assertGreater(order,target-.25);self.assertLess(order,target+.25)
        print('NONLINEAR_METHOD_CONVERGENCE',slopes,flush=True)

    def test_candidate_order_and_reverse(self):
        m=Chain(2); from scipy.integrate import solve_ivp
        ref=solve_ivp(m.rhs,(0,.4),np.r_[m.q0,m.p0],method='DOP853',rtol=2e-13,atol=2e-15,max_step=.005).y[:,-1]
        for o in (2,4):
            c=Candidate('b2sfull',(0,1),(('A','R1'),'R2'),2,o)
            es=[np.linalg.norm(integrate(m,c,h,.4,.2)['states'][-1]-ref) for h in (.05,.025,.0125)]
            self.assertGreater(np.log2(es[-2]/es[-1]),o-.3)
        for c in ('verlet','chin4a','p2','p4',Candidate('b2sfull',(0,1),('R2',('A','R1')),4,4)):
            a=integrate(m,c,.025,.2,.2)
            back=Chain(2); back.q0=a['states'][-1,:m.d].copy();back.p0=a['states'][-1,m.d:].copy()
            z=integrate(back,c,-.025,.2,.2)['states'][-1]
            np.testing.assert_allclose(z,np.r_[m.q0,m.p0],atol=1e-11)

    def test_symplectic_jacobian(self):
        m=Chain(2); d=m.d; eye=np.eye(2*d);eps=1e-6
        J=np.block([[np.zeros((d,d)),np.eye(d)],[-np.eye(d),np.zeros((d,d))]])
        for method in ('chin4a','p4',Candidate('b2shalf',(0,),('R1',('R2','A')),2,4)):
            def f(z):
                p=Prepared(m,method,.03);q=z[:d].copy();v=z[d:].copy();c=ForceCache(m,p.r,Counters())
                if p.processor:p.process(q,v,c)
                p.step(q,v,c)
                if p.processor:p.process(q,v,c,True)
                return np.r_[q,v]
            z=np.r_[m.q0,m.p0]
            D=np.column_stack([(f(z+eps*v)-f(z-eps*v))/(2*eps) for v in eye])
            self.assertLess(np.linalg.norm(D.T@J@D-J),2e-7)

    def test_actual_processor_inverse_and_output(self):
        m=Chain(2)
        for name in ('p2','p4'):
            p=Prepared(m,name,.04);q=m.q0.copy();v=m.p0.copy();c=ForceCache(m,p.r,Counters())
            p.process(q,v,c);p.process(q,v,c,True)
            np.testing.assert_allclose(np.r_[q,v],np.r_[m.q0,m.p0],atol=2e-15)
            res=integrate(m,name,.025,.4,.2)
            self.assertEqual(res['counters']['physical_outputs'],3)
            self.assertGreater(res['counters']['hvps'][0],16)
        self.assertEqual(processor_word(.1,2,4,True),[(k,-v) for k,v in reversed(processor_word(.1,2,4))])

    def test_unstable_point_and_search(self):
        m=Chain(2)
        a=integrate(m,'yoshida4',.2,20,.2)
        b=integrate(m,'yoshida4',.025,2,.2)
        self.assertIsNotNone(a['failure']);self.assertIsNone(b['failure'])
        ids=list('abcdefghij');p=RandomWithoutReplacement(ids,1)
        t=anytime_trace(p,lambda k:ord(k),10)
        self.assertEqual(len({x['id'] for x in t}),10)
        with self.assertRaises(RuntimeError):ExternalAI(None).propose([])

if __name__=='__main__': unittest.main(verbosity=2)
