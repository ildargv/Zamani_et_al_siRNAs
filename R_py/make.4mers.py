from itertools import product
a = [''.join(c) for c in product('AGCU', repeat=4)]
print('\n'.join(a))