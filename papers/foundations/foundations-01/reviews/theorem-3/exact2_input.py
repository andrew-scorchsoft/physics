"""Prints the 15 two-qubit bases and one valid sign triple each, for exact2.c."""
from game_values import Setup
S=Setup(2)
for i,x in enumerate(S.X): print(*[v-1 for v in x[1:]],*[S.ans[i,0,v] for v in x[1:]])
