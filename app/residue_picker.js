function attachResiduePicker(viewer, sequence, links = null) {
    const strip = document.getElementById("residue-strip");
    const status = document.getElementById("residue-status");
    const buttons = new Map();
    const linkPanel = document.getElementById("residue-links");
    const markers = [];
    const selectBox = document.getElementById("metapath-residue");
    const partners = new Set();
    const residuesByKey = new Map(sequence.map(residue => [key(residue), residue]));
    const metapathKeys = new Set((links?.edges ?? []).flatMap(link => link.endpoints.map(key)));
    let selectedButton;

    function key({ chain, resi, icode }) {
        return JSON.stringify([chain || "", Number(resi), (icode || "").trim()]);
    }

    function highlightLinks(residue) {
        if (!linkPanel || !links) return;
        const residueKey = key(residue);
        for (const partnerKey of partners) {
            const button = buttons.get(partnerKey);
            if (button) delete button.dataset.metapath;
        }
        partners.clear();
        const scoreKey = links.score_key ?? "recurrency";
        const connected = links.edges.flatMap(link => {
            const score = link[scoreKey];
            if (score < links.threshold) return [];
            const index = link.endpoints.findIndex(endpoint => key(endpoint) === residueKey);
            return index < 0 ? [] : [{ link, score, partner: link.endpoints[1 - index] }];
        }).sort((a, b) => b.score - a.score);
        linkPanel.replaceChildren();
        if (!connected.length) {
            linkPanel.textContent = "No connected links at the current cutoff.";
            return;
        }
        const list = document.createElement("ul");
        for (const { link, score, partner } of connected) {
            const [start, end] = link.endpoints;
            markers.push(viewer.addCylinder({
                start: start.xyz, end: end.xyz, radius: 0.16 + 0.24 * score / (links.maximum || 100),
                color: link.color || "#087E83",
            }));
            const partnerKey = key(partner);
            if (!partners.has(partnerKey) && partnerKey !== residueKey) {
                partners.add(partnerKey);
                const button = buttons.get(partnerKey);
                if (button) button.dataset.metapath = "partner";
                markers.push(viewer.addSphere({center: partner.xyz, radius: 1.15, color: "#087E83"}));
            }
            const item = document.createElement("li");
            item.textContent = `${partner.resname} ${partner.resi} · Chain ${partner.chain || "—"} · ${score.toFixed(links.decimals ?? 2)}${links.suffix ?? "%"}`;
            list.appendChild(item);
        }
        linkPanel.appendChild(list);
    }

    function select(residue) {
        const button = buttons.get(key(residue));
        if (!button) return;
        if (selectedButton) {
            selectedButton.setAttribute("aria-pressed", "false");
            delete selectedButton.dataset.metapath;
        }
        if (selectBox) {
            selectBox.value = metapathKeys.has(key(residue)) ? key(residue) : "";
        }
        button.setAttribute("aria-pressed", "true");
        selectedButton = button;
        status.textContent = button.title;
        for (const marker of markers.splice(0)) viewer.removeShape(marker);
        const selector = {chain: residue.chain, resi: residue.resi, atom: "CA"};
        for (const atom of viewer.selectedAtoms(selector)) {
            if (key(atom) !== key(residue)) continue;
            markers.push(viewer.addSphere({
                center: {x: atom.x, y: atom.y, z: atom.z}, radius: 1.25, color: residue.sphere_color || "#db2777",
            }));
        }
        highlightLinks(residue);
        if (links) button.dataset.metapath = "selected";
        viewer.render();
    }

    for (const residue of sequence) {
        const button = document.createElement("button");
        button.type = "button";
        button.setAttribute("aria-pressed", "false");
        button.title = `${residue.name} ${residue.resi}${residue.icode} · Chain ${residue.chain || "—"}`;
        if (residue.role) {
            button.dataset.role = residue.role;
            button.title += ` · ${residue.role}`;
        }
        if (residue.sequence_color) {
            button.style.backgroundColor = residue.sequence_color;
            button.style.color = residue.sequence_text;
        }
        if (residue.detail) button.title += ` · ${residue.detail}`;
        button.setAttribute("aria-label", button.title);
        button.textContent = residue.letter;
        const position = document.createElement("small");
        position.textContent = `${residue.resi}${residue.icode}`;
        button.appendChild(position);
        button.addEventListener("click", () => select(residue));
        buttons.set(key(residue), button);
        strip.appendChild(button);
    }

    if (selectBox) {
        const placeholder = document.createElement("option");
        placeholder.value = "";
        placeholder.textContent = "Choose a residue";
        selectBox.appendChild(placeholder);
        for (const [residueKey, residue] of residuesByKey) {
            if (!metapathKeys.has(residueKey)) continue;
            const option = document.createElement("option");
            option.value = residueKey;
            option.textContent = `${residue.name} ${residue.resi}${residue.icode} · Chain ${residue.chain || "—"}`;
            selectBox.appendChild(option);
        }
        selectBox.addEventListener("change", () => {
            const button = buttons.get(selectBox.value);
            if (button) {
                button.click();
                button.scrollIntoView({block: "nearest", inline: "nearest"});
            }
        });
    }

    viewer.setClickable({}, true, atom => {
        const button = buttons.get(key(atom));
        if (!button) return;
        button.click();
        button.scrollIntoView({block: "nearest", inline: "nearest"});
    });
    viewer.render();
}
