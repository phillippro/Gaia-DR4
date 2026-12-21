import unittest
from joint import np, propagate, orientation, C, D, PLX, PM


class Joint(unittest.TestCase):
    def test_rotation(self):
        z = np.random.default_rng(2).random((100,3))
        u = orientation(z).reshape(-1,3,2)
        np.testing.assert_allclose((u**2).sum(axis=1),1)
        np.testing.assert_allclose((u[:,:,0]*u[:,:,1]).sum(axis=1),0,atol=1e-14)

    def test_delay(self):
        t = np.array([-26.,0.,2.])
        u,xy,k = propagate(t)
        np.testing.assert_allclose(u+(D/k-D)/C,t,atol=1e-9)
        self.assertGreater(u[-1],t[-1])
        self.assertGreater(k[-1],1)
        np.testing.assert_allclose(xy[1],0)

    def test_perspective(self):
        t = np.array([1.,2.])
        u,xy,k = propagate(t,False)
        np.testing.assert_allclose(u,t)
        self.assertGreater(xy[1,1],2*xy[0,1])
