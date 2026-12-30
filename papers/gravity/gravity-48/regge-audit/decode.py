import re, hashlib

raw = open("original/all_computations.nb", "rb").read()
assert (
    hashlib.sha256(raw).hexdigest()
    == "c4ee213ff5ec7cdefd57f6b634f5a55fb7bca9cd3cd22c4aa5969ed614abf268"
), "Check the notebook version"
src = raw.decode("utf8")
with open("cells", "w") as f:
    for x in re.finditer(r'Cell\[BoxData\[(.*?)\],\s*"(Input|Code)"', src, re.S):
        s = x[1].replace("\\\n", "")
        s = re.sub(r'SubscriptBox\["(\w+)",\s*"(\w+)"\]', r'"\1\2"', s)
        s = s.replace("SuperscriptBox[", '"^("').replace("FractionBox[", '"/("')
        s = (
            "".join(re.findall(r'"([^"]*)"', s))
            .replace(r"\[IndentingNewLine]", "\n")
            .replace(r"\[Rule]", "->")
        )
        print(src.count("\n", 0, x.start()) + 1, s, file=f)
