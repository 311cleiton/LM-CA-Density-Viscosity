# Read-only dump of a .docx: paragraphs and tables in document order (Julia stdlib only).
# Superscript runs are marked with ^, subscript runs with _; each table row is printed as
#   r<n>: cell | cell | ...
# between [TABLE k] and [END TABLE k].
#
# Usage:  julia dump_docx.jl <file.docx>
# A copy of reports/_source/dump_docx.jl; tools/extract_bergua.jl uses it to read the supporting information of
# Bergua 2022.

const TAR = "C:/Windows/System32/tar.exe"     # Windows bsdtar, reads .zip containers such as .docx

# word/document.xml of a .docx, unpacked from a copy in a temporary folder (the original is never touched)
function docx_xml(file)
    mktempdir() do dir
        cp(file, joinpath(dir, "x.docx"))
        run(`$TAR -xf $(joinpath(dir, "x.docx")) -C $dir word/document.xml`)
        read(joinpath(dir, "word", "document.xml"), String)
    end
end

unesc(s) = replace(s, "&lt;" => "<", "&gt;" => ">", "&quot;" => "\"", "&apos;" => "'", "&amp;" => "&")

# text of an XML fragment, marking superscript (^) / subscript (_) runs; includes equation (m:t) text
function frag_text(f)
    out = IOBuffer()
    for m in eachmatch(r"<w:r[ >].*?</w:r>|<m:r>.*?</m:r>|<w:tab/>|<w:br/>|<w:sym [^>]*/>"s, f)
        s = m.match
        if s == "<w:tab/>"; print(out, "\t"); continue; end
        if s == "<w:br/>";  print(out, " / "); continue; end
        if startswith(s, "<w:sym")
            c = match(r"w:char=\"([0-9A-Fa-f]+)\"", s)
            print(out, c === nothing ? "?" : "{sym:" * c.captures[1] * "}"); continue
        end
        t = join(unesc(x.captures[1]) for x in eachmatch(r"<(?:w|m):t(?: [^>]*)?>(.*?)</(?:w|m):t>"s, s))
        isempty(t) && continue
        if occursin("w:val=\"superscript\"", s); t = "^" * t
        elseif occursin("w:val=\"subscript\"", s); t = "_" * t
        end
        print(out, t)
    end
    String(take!(out))
end

# all paragraphs and table rows of a .docx as lines of text
function docx_lines(file)
    body = match(r"<w:body>(.*)</w:body>"s, docx_xml(file)).captures[1]
    lines = String[]; ntab = 0
    for m in eachmatch(r"<w:tbl>.*?</w:tbl>|<w:p[ >].*?</w:p>"s, body)
        s = m.match
        if startswith(s, "<w:tbl>")
            ntab += 1
            push!(lines, "[TABLE $ntab]")
            for (ri, row) in enumerate(eachmatch(r"<w:tr[ >].*?</w:tr>"s, s))
                cells = [strip(frag_text(c.match)) for c in eachmatch(r"<w:tc>.*?</w:tc>"s, row.match)]
                push!(lines, "  r$ri: " * join(cells, " | "))
            end
            push!(lines, "[END TABLE $ntab]")
        else
            t = strip(frag_text(s))
            isempty(t) || push!(lines, t)
        end
    end
    return lines
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia dump_docx.jl <file.docx>")
    foreach(println, docx_lines(ARGS[1]))
end
