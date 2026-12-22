-- Layout adjustments for the manuscript PDF build.
-- The Markdown source keeps GitHub-friendly figure and table markup.
-- This filter adapts that markup for the LaTeX/PDF output.

-- The Markdown source has an image with alt text "Figure N" followed by
-- a bold manual caption.  Pandoc would make an implicit figure with
-- caption "Figure N", which duplicates the manual caption in the PDF.
-- Emit a centered image only, and keep the manual caption paragraph.
function Figure(el)
  local label = pandoc.utils.stringify(el.caption)
  if label:match("^Figure%s+%d+$") then
    local block = el.content[1]
    local img = block and block.content and block.content[1]
    if img and img.t == "Image" then
      img.caption = pandoc.Inlines({})
      img.attributes["width"] = "100%"
      return {
        pandoc.RawBlock("latex", "\\begin{center}"),
        pandoc.Para({ img }),
        pandoc.RawBlock("latex", "\\end{center}")
      }
    end
  end
end

-- Table 1 (protocols by phase) has nine columns and is readable only in
-- landscape orientation.  Keep its manual caption on the same landscape
-- page.  Other tables stay in portrait orientation.
function Blocks(blocks)
  local out = pandoc.Blocks({})
  local i = 1
  while i <= #blocks do
    local block = blocks[i]
    if block.t == "Table" and #out > 0
        and out[#out].t == "Para"
        and pandoc.utils.stringify(out[#out]):match("^Table 1%.") then
      local caption = out:remove(#out)
      out:insert(pandoc.RawBlock("latex", "\\begin{landscape}"))
      out:insert(caption)
      out:insert(block)
      out:insert(pandoc.RawBlock("latex", "\\end{landscape}"))
    else
      if block.t == "Table" and #out > 0
          and out[#out].t == "Para"
          and pandoc.utils.stringify(out[#out]):match("^Table 4%.") then
        -- Keep the two-row Table 4 on one page with its caption.
        local caption = out:remove(#out)
        out:insert(pandoc.RawBlock("latex", "\\newpage"))
        out:insert(caption)
        out:insert(block)
      else
        out:insert(block)
      end
    end
    i = i + 1
  end
  return out
end
