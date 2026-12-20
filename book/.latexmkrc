$pdf_mode = 4;   # LuaLaTeX
$lualatex = 'lualatex -shell-escape -synctex=1 -interaction=nonstopmode -file-line-error %O %S';
$bibtex_use = 2; # biber
$out_dir = 'build';
# \include の .aux 用にサブフォルダを作成
system("mkdir -p build/chapters build-print/chapters");
