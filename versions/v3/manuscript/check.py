"""Run with Python 3. All matrix entries are pairs for a+b*sqrt(3)."""
from fractions import Fraction as F
from itertools import product
from math import prod

def add(x,y):
    return x[0]+y[0],x[1]+y[1]

def mul(x,y):
    a,b=x
    c,d=y
    return a*c+3*b*d,a*d+b*c

def scale(s,x):
    return s*x[0],s*x[1]

def total(xs):
    r=(0,0)
    for x in xs:
        r=add(r,x)
    return r

def tensor(A,B):
    return [[mul(x,y) for x in a for y in b] for a in A for b in B]

def mm(A,B):
    return [[total(mul(x,y) for x,y in zip(a,b)) for b in zip(*B)] for a in A]

def bell(M):
    return scale(F(1,2),total(M[i][j] for i in (0,3) for j in (0,3)))

o,z,h,t=(1,0),(0,0),(F(1,2),0),(0,F(1,2))
I=[[o,z],[z,o]]
J=tensor(I,I)
T=[]
for j,c in enumerate([o,t,h,z,scale(-1,h),scale(-1,t),scale(-1,o)]):
    s=[z,h,t,o,t,h,z][j]
    D=[[c,s],[s,scale(-1,c)]]
    T.append(tensor(I,D) if j%2 else tensor(D,I))
    assert mm(T[j],T[j])==J and T[j]==list(map(list,zip(*T[j])))
for i,j in product(range(7),repeat=2):
    if abs(i-j)==1 or {i,j}<={0,3,6}:
        assert mm(T[i],T[j])==mm(T[j],T[i])
base=[bell(mm(mm(T[0],T[3]),mm(T[3],T[6])))]
base.extend(bell(mm(a,b)) for a,b in zip(T,T[1:]))
assert base==[(-1,0)]+[t]*6
for tail in product((-1,1),repeat=6):
    signs=(-prod(tail),)+tail
    edge=[prod(path[i:]) for path in (tail[:3],tail[3:]) for i in range(4)]
    flips=[edge[0]*edge[3]*edge[4]*edge[7]]+[edge[i]*edge[i+1] for i in (0,1,2,4,5,6)]
    assert total(scale(u*v,x) for u,v,x in zip(signs,flips,base))==(1,3)
for a,d,p,r in product((-1,1),repeat=4):
    A,B=a*d,p*r
    plus,minus=(F((a+u*d)*(p+u*r),4)**2 for u in (1,-1))
    assert 2*(1-F(1,2))*plus+2*(1+F(1,2))*minus==1-F(A+B,2)+A*B
print("Exact two-qubit expectations and scores agree for all 64 odd signings.")
print("Both endpoint squares give the stated deficit for all 16 scalar assignments at m=n=3.")

# Words in the fan group. Spokes a,b,c,d and rim edges x,y,w.
# Reduce by cancelling equal letters separated by commuting letters.
vertices=dict(a="01",b="02",c="03",d="04",x="12",y="23",w="34")
def reduce_word(word):
    stack=[]
    for letter in word:
        for k in reversed(range(len(stack))):
            last=stack[k]
            if last==letter:
                stack.pop(k)
                break
            if set(vertices[last]).isdisjoint(vertices[letter]):
                stack.append(letter)
                break
        else:
            stack.append(letter)
    return ''.join(stack)

def same(g,h):
    return not reduce_word(g[::-1]+h)

cycle=['ab','bx','y','cw','cd']
contexts=['abcd','ax','bxy','cyw','dw']
terms=[]
for i,(u,v) in enumerate(zip(cycle[-1:]+cycle,cycle)):
    assert same(u+u,'') and same(u+v,v+u) and same(u+v,contexts[i])
    terms.append(['',u,v,contexts[i]])

for indices,prefix in [([1,2,3,4],''),([4,0,1],'b')]:
    words=[q for i in indices for q in terms[i]]
    for g,h in product(words,repeat=2):
        left,right=reduce_word(prefix+g),reduce_word(prefix+h)
        assert max(len(left),len(right))<=3
        assert same(left[::-1]+right,g[::-1]+h)
print("All five fan products and both degree-three Gram representations agree.")
