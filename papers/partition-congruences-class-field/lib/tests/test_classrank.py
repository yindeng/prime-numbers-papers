from primelab.classrank import lrank

def test_known_groups():
    assert lrank(23, 3, 3) == 1          # Cl(-23) = Z/3
    assert lrank(47, 5, 5) == 1          # Cl(-47) = Z/5
    assert lrank(3299, 27, 3) == 2       # Cl(-3299) = Z/3 x Z/9
    assert lrank(4027, 9, 3) == 2        # Cl(-4027) = Z/3 x Z/3
    assert lrank(4027, 9, 5) == 0

def test_cyclic_nine():
    assert lrank(199, 9, 3) == 1         # Cl(-199) = Z/9
