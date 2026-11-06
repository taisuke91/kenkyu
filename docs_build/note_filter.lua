-- 研究ノートを HTML にするときの変換（pandoc の Lua フィルタ）
-- 1. 【修正済み】などの状態を、色つきのラベルにする
-- 2. 表を横スクロールできる箱で包む（スマホで表がはみ出さないように）

local STATUS = {
  { "【修正済み】", "done", "修正済み" },
  { "【一部修正】", "partial", "一部修正" },
  { "【未修正】", "open", "未修正" },
  { "【新規】", "new", "新規" },
  { "【解消】", "done", "解消" },
}

-- 文字列の中の【…】を探し、ラベルの HTML に置き換えた要素の列を返す
local function split_status(text)
  local out = {}
  local pos = 1
  while true do
    local best_a, best_b, best = nil, nil, nil
    for _, s in ipairs(STATUS) do
      local a, b = text:find(s[1], pos, true)
      if a and (best_a == nil or a < best_a) then
        best_a, best_b, best = a, b, s
      end
    end
    if best_a == nil then break end
    if best_a > pos then
      table.insert(out, pandoc.Str(text:sub(pos, best_a - 1)))
    end
    table.insert(out, pandoc.RawInline("html",
      '<span class="pill pill-' .. best[2] .. '">' .. best[3] .. "</span>"))
    pos = best_b + 1
  end
  if #out == 0 then return nil end
  if pos <= #text then
    table.insert(out, pandoc.Str(text:sub(pos)))
  end
  return out
end

function Str(el)
  return split_status(el.text)
end

function Table(tbl)
  return {
    pandoc.RawBlock("html", '<div class="table-wrap">'),
    tbl,
    pandoc.RawBlock("html", "</div>"),
  }
end
