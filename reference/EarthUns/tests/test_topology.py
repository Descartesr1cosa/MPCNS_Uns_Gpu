import sys
from pathlib import Path
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from trace_topology import np, dipole, trace, bracket


class TopologyTests(unittest.TestCase):
    def test_analytic_dipole_closed_and_uniform_imf(self):
        seeds=np.array([[5.,0,0],[8.,0,0],[12.,0,0]])
        outside=lambda x: np.linalg.norm(x,axis=1)>20
        for step in (.12,.06):
            labels,_=trace(lambda x: dipole(x,np.array([0.,0.,-30000.])),seeds,3.5,outside,step)
            self.assertEqual(labels,['closed']*3)
        labels,_=trace(lambda x: np.tile([0.,0.,5.],(len(x),1)),seeds,3.5,outside)
        self.assertEqual(labels,['IMF']*3)

    def test_null_and_disconnected_classifications_are_unresolved(self):
        labels,_=trace(lambda x: np.zeros_like(x),np.array([[5.,0,0]]),3.5,lambda x: x[:,0]>20)
        self.assertEqual(labels,['unknown'])
        self.assertIsNone(bracket([5,6,7],['closed','unknown','IMF']))
        self.assertIsNone(bracket([5,6,7],['closed','IMF','closed']))
        self.assertEqual(bracket([5,6,7],['closed','closed','IMF']),[6,7])


if __name__=='__main__':
    unittest.main()
