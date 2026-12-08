// ImageJ / FIJI Macro: Automated Nuclear Segmentation & Marker Quantification
// Equivalent workflow to 04-microscopy-cell-segmentation/cell_pipeline.py
// Usage in FIJI: Plugins -> Macros -> Run... and select a folder containing *_DAPI.png and *_Ki67.png

inputDir = getDirectory("Choose Microscopy Data Directory");
outputDir = inputDir + "fiji_results" + File.separator;
File.makeDirectory(outputDir);

list = getFileList(inputDir);
setBatchMode(true);

run("Set Measurements...", "area mean standard min perimeter shape redirect=None decimal=3");

for (i = 0; i < list.length; i++) {
    if (endsWith(list[i], "_DAPI.png")) {
        baseName = replace(list[i], "_DAPI.png", "");
        ki67File = baseName + "_Ki67.png";
        if (!File.exists(inputDir + ki67File)) continue;

        open(inputDir + list[i]);
        dapiTitle = getTitle();
        open(inputDir + ki67File);
        ki67Title = getTitle();

        // 1. Background subtraction & denoising on DAPI channel
        selectWindow(dapiTitle);
        run("Duplicate...", "title=DAPI_mask");
        run("Gaussian Blur...", "sigma=1.2");
        run("Subtract Background...", "rolling=50");

        // 2. Otsu threshold + fill holes + watershed splitting of touching nuclei
        setAutoThreshold("Otsu dark");
        setOption("BlackBackground", true);
        run("Convert to Mask");
        run("Fill Holes");
        run("Watershed");

        // 3. Populate ROI Manager with segmented nuclei
        roiManager("Reset");
        run("Analyze Particles...", "size=80-Infinity circularity=0.35-1.00 exclude add");

        // 4. Measure Ki-67 intensity inside every nuclear ROI (guard empty FOVs)
        selectWindow(ki67Title);
        run("Clear Results");
        if (roiManager("count") > 0) {
            roiManager("Measure");
            saveAs("Results", outputDir + baseName + "_Ki67_nuclei.csv");
            roiManager("Save", outputDir + baseName + "_ROIs.zip");
        } else {
            File.saveString("Area,Mean,StdDev,Min,Max,Perim.,Circ.,AR,Round,Solidity\n", outputDir + baseName + "_Ki67_nuclei.csv");
        }

        run("Close All");
    }
}

setBatchMode(false);
print("FIJI nuclear quantification complete. Results saved to: " + outputDir);
