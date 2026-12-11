from primelab import provenance, provenance_line

def test_provenance():
    p = provenance()
    assert p['commit'] is None or len(p['commit']) == 40
    assert provenance_line().startswith('# primelab commit')
