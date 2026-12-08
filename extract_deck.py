import zipfile, re, sys
p = r"EL_Phase1_Teratogen_Exclusion_ML.pptx"
z = zipfile.ZipFile(p)
names = sorted([n for n in z.namelist() if re.match(r"ppt/slides/slide\d+\.xml$", n)], key=lambda x: int(re.search(r"\d+", x).group()))
print("slides:", len(names))
for n in names:
    xml = z.read(n).decode("utf-8", "ignore")
    texts = re.findall(r"<a:t>(.*?)</a:t>", xml, re.S)
    print("\n===== %s =====" % n)
    print("\n".join(t.strip() for t in texts if t.strip()))
