
document.getElementById("analysisForm")
    .addEventListener("submit", async function(event) {

        event.preventDefault();

        const compound =
            document.getElementById("compound").value;

        const protein =
            document.getElementById("protein").value;

        const mode =
            document.getElementById("mode").value;

        const result =
            document.getElementById("result");

        const button =
            document.querySelector("#analysisForm button");

        result.hidden = false;

        button.disabled = true;

        button.textContent = "Processing...";

        if (mode === "live") {

            result.textContent =
                "Running molecular docking using AutoDock Vina. "
                + "This may take several minutes.";

        } else {

            result.textContent =
                "Retrieving published research results.";

        }

        try {

            const response = await fetch("/analyze", {

                method: "POST",

                headers: {
                    "Content-Type": "application/json"
                },

                body: JSON.stringify({
                    compound: compound,
                    protein: protein,
                    mode: mode
                })

            });

            const data = await response.json();

            if (data.status === "success") {

                result.innerHTML = `
                    <h3>Molecular Analysis Result</h3>

                    <p><strong>Compound:</strong>
                    ${data.compound}</p>

                    <p><strong>Protein:</strong>
                    ${data.protein}</p>

                    <div class="energy-value">
                        ${data.binding_energy.toFixed(2)} kcal/mol
                    </div>

                    <p><strong>Method:</strong>
                    ${data.method}</p>

                    <p><strong>Source:</strong>
                    ${data.source}</p>

                    ${
                        data.poses !== undefined
                        ? `<p><strong>Generated Poses:</strong>
                           ${data.poses}</p>`
                        : ""
                    }

                    <p class="notice">
                        ${data.interpretation}
                    </p>
                `;

            } else {

                result.textContent = data.message;

            }

        } catch (error) {

            result.textContent =
                "Unable to complete analysis.";

            console.error(error);

        } finally {

            button.disabled = false;

            button.textContent = "Run Analysis";

        }

    });

let cy = null;
let currentNetwork = null;
document.getElementById("loadNetwork")
    .addEventListener("click", async function() {

        const button = this;

        const status =
            document.getElementById("networkStatus");

        const stats =
            document.getElementById("networkStats");

        const details =
            document.getElementById("nodeDetails");

        button.disabled = true;

        status.textContent =
            "Retrieving protein interactions from STRING...";

        try {

            const response = await fetch("/network");

            const data = await response.json();

            if (data.status !== "success") {
                throw new Error(data.message);
            }

            const s = data.statistics;

            stats.innerHTML = `
                <div class="stat-card">
                    <h3>${s.total_nodes}</h3>
                    <p>Proteins</p>
                </div>

                <div class="stat-card">
                    <h3>${s.total_edges}</h3>
                    <p>Interactions</p>
                </div>

                <div class="stat-card">
                    <h3>${s.average_degree}</h3>
                    <p>Average Degree</p>
                </div>

                <div class="stat-card">
                    <h3>${s.clustering_coefficient}</h3>
                    <p>Clustering Coefficient</p>
                </div>
            `;

            if (cy !== null) {
                cy.destroy();
            }

            cy = cytoscape({

                container: document.getElementById("cy"),

                elements: [
                    ...data.nodes,
                    ...data.edges
                ],

                style: [

                    {
                        selector: "node",
                        style: {
                            "background-color": "#087f75",
                            "label": "data(label)",
                            "color": "#183b3b",
                            "font-size": 12,
                            "font-weight": "bold",
                            "width": "mapData(degree, 0, 20, 28, 65)",
                            "height": "mapData(degree, 0, 20, 28, 65)",
                            "text-valign": "bottom",
                            "text-margin-y": 6
                        }
                    },

                    {
                        selector: "edge",
                        style: {
                            "width": "mapData(score, 0.7, 1, 1, 5)",
                            "line-color": "#8fb7b2",
                            "curve-style": "bezier",
                            "opacity": 0.7
                        }
                    },

                    {
                        selector: "node:selected",
                        style: {
                            "background-color": "#e6a23c"
                        }
                    },
                    {
    selector: "node.hub",
    style: {
        "background-color": "#e6a23c",
        "border-width": 2,
        "border-color": "#b7791f"
    }
}

                ],

                layout: {
                    name: "cose",
                    animate: false,
                    padding: 40
                }

            });

            cy.on("tap", "node", function(event) {

                const node = event.target;

                details.textContent =
                    "Protein: " + node.data("label") +
                    " | Connections: " + node.degree();

            });

            cy.on("tap", "edge", function(event) {

                const edge = event.target;

                details.textContent =
                    edge.source().data("label") +
                    " - " +
                    edge.target().data("label") +
                    " | Confidence: " +
                    edge.data("score").toFixed(3);

            });

            status.textContent =
                "Protein interaction network generated successfully.";
            displayHubGenes(data.hub_genes);
            currentNetwork = data;
        } catch (error) {

            status.textContent =
                "Network analysis failed: " + error.message;

            console.error(error);

        } finally {

            button.disabled = false;

        }

    });

function displayHubGenes(hubs) {

    const tableBody =
        document.getElementById("hubTableBody");

    tableBody.replaceChildren();

    hubs.forEach(hub => {

        const row = tableBody.insertRow();

        const values = [
            hub.rank,
            hub.gene,
            hub.mcc_score,
            hub.degree,
            hub.betweenness
        ];

        values.forEach(value => {

            const cell = row.insertCell();

            cell.textContent = value;

        });

    });

    const hubNames = new Set(
        hubs.map(hub => hub.gene)
    );

    // Highlight hub genes in the PPI network

    if (cy !== null) {

        cy.nodes().forEach(node => {

            node.toggleClass(
                "hub",
                hubNames.has(node.id())
            );

        });

    }

    document.getElementById("hubStatus").textContent =
        "Hub gene analysis completed successfully.";

}

let goChart = null;
let keggChart = null;


function displayEnrichmentTable(results, tableId) {

    const body = document.getElementById(tableId);

    body.replaceChildren();

    results.forEach(item => {

        const row = body.insertRow();

        const values = [
            item.description,
            item.gene_count,
            Number(item.fdr).toExponential(2)
        ];

        values.forEach(value => {

            row.insertCell().textContent = value;

        });

    });

}


function createEnrichmentChart(results, canvasId, color) {

    return new Chart(

        document.getElementById(canvasId),

        {
            type: "bar",

            data: {

                labels: results.map(
                    item => item.description
                ),

                datasets: [{

                    label: "-log10(FDR)",

                    data: results.map(
                        item => -Math.log10(
                            Math.max(item.fdr, 1e-300)
                        )
                    ),

                    backgroundColor: color,

                    borderRadius: 5

                }]

            },

            options: {

                indexAxis: "y",

                responsive: true,

                maintainAspectRatio: false,

                plugins: {
                    legend: {
                        display: false
                    }
                },

                scales: {
                    x: {
                        beginAtZero: true,
                        title: {
                            display: true,
                            text: "-log10(FDR)"
                        }
                    }
                }

            }

        }

    );

}


document.getElementById("loadEnrichment")
    .addEventListener("click", async function() {

        const button = this;

        const status = document.getElementById(
            "enrichmentStatus"
        );

        if (currentNetwork === null) {

            status.textContent =
                "Please generate the PPI network first.";

            return;

        }

        button.disabled = true;

        status.textContent =
            "Running GO and KEGG enrichment analysis...";

        try {

            const response = await fetch("/enrichment", {

                method: "POST",

                headers: {
                    "Content-Type": "application/json"
                },

                body: JSON.stringify({
                    nodes: currentNetwork.nodes
                })

            });

            const data = await response.json();

            if (data.status !== "success") {

                throw new Error(data.message);

            }

            displayEnrichmentTable(
                data.go, "goTableBody"
            );

            displayEnrichmentTable(
                data.kegg, "keggTableBody"
            );

            if (goChart) {
                goChart.destroy();
            }

            if (keggChart) {
                keggChart.destroy();
            }

            goChart = createEnrichmentChart(
                data.go,
                "goChart",
                "#087f75"
            );

            keggChart = createEnrichmentChart(
                data.kegg,
                "keggChart",
                "#367ca5"
            );

            status.textContent =
                "Analysis completed. " +
                data.go_total +
                " significant GO processes and " +
                data.kegg_total +
                " significant KEGG pathways found. " +
                "Displaying up to 10 of each.";

        } catch (error) {

            status.textContent =
                "Analysis failed: " + error.message;

        } finally {

            button.disabled = false;

        }

    });

let moleculeViewer = null;

let spinning = false;


document.getElementById("loadStructure")
    .addEventListener("click", async function() {

        const button = this;

        const compound =
            document.getElementById("compound").value;

        const protein =
            document.getElementById("protein").value;

        const mode =
            document.getElementById("viewerMode").value;

        const status =
            document.getElementById("viewerStatus");

        if (!compound || !protein) {

            status.textContent =
                "Select a compound and protein first.";

            return;

        }

        button.disabled = true;

        status.textContent =
            "Loading molecular structure...";

        try {

            const params = new URLSearchParams({
                compound: compound,
                protein: protein,
                mode: mode
            });

            const response = await fetch(
                "/structure?" + params.toString()
            );

            const data = await response.json();

            if (data.status !== "success") {

                throw new Error(data.message);

            }

            if (moleculeViewer === null) {

                moleculeViewer = $3Dmol.createViewer(
                    document.getElementById(
                        "moleculeViewer"
                    ),
                    {
                        backgroundColor: "white"
                    }
                );

            }

            moleculeViewer.spin(false);

            spinning = false;

            document.getElementById(
                "spinStructure"
            ).textContent = "Rotate";

            moleculeViewer.removeAllModels();

            moleculeViewer.removeAllSurfaces();

            if (mode === "protein") {

                moleculeViewer.addModel(
                    data.structure,
                    data.format
                );

                moleculeViewer.setStyle({}, {
                    cartoon: {
                        color: "spectrum"
                    }
                });

            }

            else if (mode === "ligand") {

                moleculeViewer.addModel(
                    data.structure,
                    data.format
                );

                moleculeViewer.setStyle({}, {
                    stick: {},
                    sphere: {
                        scale: 0.25
                    }
                });

            }

            else if (mode === "complex") {

                const receptorModel =
                    moleculeViewer.addModel(
                        data.protein_structure,
                        "pdbqt"
                    );

                receptorModel.setStyle({}, {
                    cartoon: {
                        color: "teal"
                    }
                });

                receptorModel.setStyle(
                    {elem: "Zn"},
                    {
                        sphere: {
                            color: "gray",
                            radius: 0.8
                        }
                    }
                );

                const ligandModel =
                    moleculeViewer.addModel(
                        data.ligand_structure,
                        "pdbqt"
                    );

                ligandModel.setStyle({}, {
                    stick: {},
                    sphere: {
                        scale: 0.25
                    }
                });

            }

            moleculeViewer.zoomTo();

            moleculeViewer.render();

            status.textContent =
                "3D structure loaded successfully.";

        } catch (error) {

            status.textContent =
                "Visualization failed: " + error.message;

            console.error(error);

        } finally {

            button.disabled = false;

        }

    });


document.getElementById("resetView")
    .addEventListener("click", function() {

        if (moleculeViewer) {

            moleculeViewer.zoomTo();

            moleculeViewer.render();

        }

    });


document.getElementById("spinStructure")
    .addEventListener("click", function() {

        if (!moleculeViewer) {
            return;
        }

        spinning = !spinning;

        moleculeViewer.spin(
            spinning ? "y" : false
        );

        this.textContent =
            spinning ? "Stop Rotation" : "Rotate";

    });

const modeSelect = document.getElementById("mode");

const proteinSelect = document.getElementById("protein");

const allProteinOptions = Array.from(
    proteinSelect.options
).map(option => option.cloneNode(true));

const liveProteins = [
    "MMP-13",
    "IL-1beta",
    "ADAMTS-5",
    "MMP-7",
    "MD-2"
];

function updateProteinOptions() {

    const previousValue = proteinSelect.value;

    proteinSelect.replaceChildren();

    allProteinOptions.forEach(option => {

        if (
            modeSelect.value === "published" ||
            option.value === "" ||
            liveProteins.includes(option.value)
        ) {

            proteinSelect.appendChild(
                option.cloneNode(true)
            );

        }

    });

    proteinSelect.value = previousValue;

    if (proteinSelect.selectedIndex === -1) {

        proteinSelect.selectedIndex = 0;

    }

    document.getElementById("result").hidden = true;

}

modeSelect.addEventListener(
    "change",
    updateProteinOptions
);

updateProteinOptions();

