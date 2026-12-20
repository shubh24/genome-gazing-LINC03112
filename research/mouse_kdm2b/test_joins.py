"""Run from this folder with python3 test_joins.py ."""
from local_joins import g, joins, previous, rc, count

def junction(a,b,n=21):
    return g[3000+a-n:3000+a] + g[3000+b:3000+b+n]

def test_joins():
    for a,b in previous|{(172,470)}:
        word=junction(a,b)
        if a==278:
            assert not list(joins(word))
            word=g[3000+a-29:3000+a-21]+word
        assert list(joins(word))==[(a,b)]
        assert not list(joins(word[:-1]))
        assert not list(joins(word[1:]))
        assert not list(joins(word[:-21]+'N'+word[-20:]))
    assert junction(172,470,12)==junction(172,776,12)
    assert junction(172,470,13)!=junction(172,776,13)
    assert not list(joins(g))
    for t in (count.target,rc(count.target)):
        labels,mask=count.measure(t+'N'*(300-len(t)))
        assert 'A129' in labels and mask.bit_count()==129
    assert 'A30' not in count.measure('N'*135+count.target[:30]+'N'*135)[0]

if __name__=='__main__':
    test_joins()
    print('All tests passed.')
