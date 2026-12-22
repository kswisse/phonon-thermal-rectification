-- Layout adjustments for the manuscript PDF build.
-- The Markdown source keeps GitHub-friendly figure and table markup.
-- This filter adapts that markup for the LaTeX/PDF output.

-- The Markdown source has an image with alt text "Figure N" followed by
-- a bold manual caption.  Pandoc would make an implicit figure with
-- caption "Figure N", which duplicates the manual caption in the PDF.
-- Emit a centered image only, and keep the manual caption paragraph.
local function is_figure_label(label)
  return label:match("^Figure%s+%d+$") or label:match("^Hình%s+%d+$")
end

local function is_table_caption(text, number)
  return text:match("^Table%s+" .. number .. "%.")
      or text:match("^Bảng%s+" .. number .. "%.")
end

function Figure(el)
  local label = pandoc.utils.stringify(el.caption)
  if is_figure_label(label) then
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

-- Table 1 (protocols by phase) has nine columns.  Keep it on a normal
-- portrait page like the rest of the manuscript and use a compact font
-- and tighter column padding so that it fits.
function Blocks(blocks)
  -- Center the title, author, affiliation, corresponding-author, and
  -- manuscript-status block on the first page.  The Markdown source keeps
  -- these as normal left-aligned paragraphs for GitHub readability.
  if #blocks > 1 and blocks[1].t == "Header" and blocks[1].level == 1 then
    local hr = nil
    for j = 2, #blocks do
      if blocks[j].t == "HorizontalRule" then
        hr = j
        break
      end
    end
    if hr then
      local front = pandoc.Blocks({})
      front:insert(pandoc.RawBlock("latex", "\\begin{center}"))
      for j = 1, hr - 1 do
        front:insert(blocks[j])
      end
      front:insert(pandoc.RawBlock("latex", "\\end{center}"))
      for j = hr, #blocks do
        front:insert(blocks[j])
      end
      blocks = front
    end
  end

  local out = pandoc.Blocks({})
  local i = 1
  while i <= #blocks do
    local block = blocks[i]
    if block.t == "Table" and #out > 0
        and out[#out].t == "Para"
        and is_table_caption(pandoc.utils.stringify(out[#out]), "1") then
      local caption = out:remove(#out)
      out:insert(pandoc.RawBlock("latex", "\\begingroup\\scriptsize\\setlength{\\tabcolsep}{2pt}"))
      out:insert(caption)
      out:insert(block)
      out:insert(pandoc.RawBlock("latex", "\\endgroup"))
    else
      if block.t == "Table" and #out > 0
          and out[#out].t == "Para"
          and is_table_caption(pandoc.utils.stringify(out[#out]), "4") then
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
