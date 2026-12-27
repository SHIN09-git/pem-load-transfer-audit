"""Small exact tests for certificate orientation, units and invalid witnesses."""
from fractions import Fraction as Q
from math import comb
import unittest

from proof import D,bernstein,lower,positive,upper
from spectra import C,T,Spectrum,coordinates,verify_constants


class Tests(unittest.TestCase):
    def test_conversion(self):
        verify_constants()
        for angle,x,y in [(0,1000,0),(-90,0,-1000),(90,0,1000),(180,-1000,0)]:
            self.assertEqual(coordinates("0.001",str(angle)),(x*T//1000,y*T//1000))

    def test_subdivision(self):
        # Both polynomials are positive at the endpoints. Only the first
        # stays nonnegative in the middle.
        self.assertTrue(positive([4,-1,4]))
        self.assertFalse(positive([4,-8,4]))

    def test_polynomial(self):
        freq = (C//5,C,3*C)
        weights = [5,-2,4,-3,1,2]
        co = bernstein(freq,weights)
        for u in (Q(0),Q(1,27),Q(3,2),Q(56)):
            s = u/(1+u)
            v = sum(a*comb(5,j)*s**j*(1-s)**(5-j) for j,a in enumerate(co))
            dot = sum((a-b*Q(k,C)*u)/(1+(Q(k,C)*u)**2)
                      for a,b,k in zip(weights[:3],weights[3:],freq,strict=True))
            self.assertLess(v*dot,0)

    def test_series_plus_one_pole(self):
        # R=2, ell=1, m=4, u=1 at 1 kHz. Z=4-i milliohm.
        s = Spectrum("toy","GEIS",1,1,(C,),(4*T,-T))
        u = upper(s,[D,[(0,2*D),(D//2,2*D)]])
        self.assertLessEqual(u,2)
        self.assertGreaterEqual(upper(s,[0,[(0,2*D),(D//2,2*D)]]),T)
        with self.assertRaises(AssertionError):
            upper(s,[0,[(D,1)]])

    def test_dual_directions(self):
        s = Spectrum("toy","GEIS",1,1,(C,C*2),(3*T,5*T,0,0))
        # Nonincreasing real part forces max component change >=1 mOhm.
        self.assertEqual(lower(s,[-1,1,0,0])[0],T-1)
        for w in ([1,-1,0,0],[0,0,1,0],[0,0,0,-1]):
            with self.assertRaises(AssertionError):
                lower(s,w)


if __name__=="__main__":
    unittest.main()
