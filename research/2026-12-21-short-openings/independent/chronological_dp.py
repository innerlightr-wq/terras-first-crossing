"""Independent forward-bit count of all 101-bit words surviving height pruning.
Counts symbolic words, not low positive seeds; it does not redo modular joining.
"""
import json

FLOORS=(74,76,76,80,80,80,80,84)

def count_words():
    states={(0,0):1}
    for t in range(101):
        nxt={}
        for (r,a),ways in states.items():
            for change in ((0,) if t==0 else (0,1)):
                rr=r+change
                if rr>14:
                    continue
                if change and 200*(74-t-FLOORS[(rr+1)//2]-rr%2)+317*a<0:
                    continue
                bit=1-rr%2
                state=(rr,a+bit)
                nxt[state]=nxt.get(state,0)+ways
        states=nxt
    counts=[0]*15
    for (r,a),ways in states.items():
        if 200*(74-101-FLOORS[(r+1)//2])+317*a>=0:
            counts[r]+=ways
    return counts

if __name__=='__main__':
    c=count_words()
    expected=[1,36,1691,32342,740684,8411750,124327338,1100424265,
              11822438623,82967161082,692561498220,3979799794416,
              26898865948495,98912991187522,570644231697620]
    if c != expected:
        raise ValueError('chronological symbolic count regression')
    print(json.dumps({'horizon':101,'admissible_words_by_changes':c,'total':sum(c)},indent=2))
