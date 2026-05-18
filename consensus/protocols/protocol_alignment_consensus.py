# -*- coding: utf-8 -*-
# **************************************************************************
# *
# * Authors:     you (you@yourinstitution.email)
# *
# * your institution
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'you@yourinstitution.email'
# *
# **************************************************************************

from enum import Enum

from pyworkflow.constants import BETA
import pyworkflow.protocol.params as params
from pyworkflow.utils import Message
from pyworkflow.object import Integer, Set
from pwem.protocols import EMProtocol
from pwem.objects import Volume
from consensus.alignment.angular_consensus import angular_consensus
from tomo.objects import SetOfSubTomograms, SetOfCoordinates3D
from tomo.constants import SCIPION
import numpy as np

OUTPUT_COORDINATES_NAME = 'coordinates'

class outputs(Enum):
    count = Integer


class ProtAlignmentConsensus(EMProtocol):
    """
    This protocol will print hello world in the console
    IMPORTANT: Classes names should be unique, better prefix them
    """
    _label = 'alignment consensus'
    _devStatus = BETA
    _possibleOutputs = {OUTPUT_COORDINATES_NAME: SetOfCoordinates3D}

    # -------------------------- DEFINE param functions ----------------------
    def _defineParams(self, form):
        """ Define the input parameters that will be used.
        Params:
            form: this is the form to be populated with sections and params.
        """
        def __init__(self, **kwargs):
            super().__init__(**kwargs)
            self.inST1dict = None
            self.inST2dict = None
            self.presentTsIds = None
            self.consensus = None

        form.addSection(label=Message.LABEL_INPUT)
        form.addParam('inputSubtomos1', params.PointerParam,
                      pointerClass='SetOfSubTomograms',
                      label="Subtomograms 1",
                      important=True,
                      help='Select the set of subtomograms to consensuate')
        form.addParam('inputSubtomos2', params.PointerParam,
                      pointerClass='SetOfSubTomograms',
                      label="Subtomograms 2",
                      important=True,
                      help='Select the set of subtomograms to consensuate')

        form.addParam('threshold', params.FloatParam,
                      default='2',
                      label='Angular threshold (degrees)', important=True,
                      help='TODO')

    # --------------------------- STEPS functions ------------------------------
    def _insertAllSteps(self):
        # Insert processing steps
        self._initialize()
        closeSetStepDeps = []
        for tsId in self.inST1dict.keys():
            pId = self._insertFunctionStep(self.consensusStep, tsId, needsGPU=False)
            pId = self._insertFunctionStep(self.createOutputStep, tsId,
                                           prerequisites=pId,
                                           needsGPU=False)
            closeSetStepDeps.append(pId)
        self._insertFunctionStep(self.closeOutputSet,
                                 prerequisites=closeSetStepDeps,
                                 needsGPU=False)
        


    def _initialize(self):
        # Compute matching TS id among coordinates
        subtomoTsIds1 = self.inputSubtomos1.get().getTSIds()
        subtomoTsIds2 = self.inputSubtomos2.get().getTSIds()

        self.presentTsIds = set(subtomoTsIds1) & set(subtomoTsIds2)

        # Validate the intersection
        if len(self.presentTsIds) > 0:
            self.info("Tilt series associated in coordinates, and tilt series are %s" % self.presentTsIds)
        else:
            raise Exception("There isn't any common tilt-series ids among the coordinates, and tilt-series "
                            "introduced.")
        
        self.inST1dict = {}
        self.inST2dict = {}
        for tsId in self.presentTsIds:
            subtomos1 = [subtomo.clone() for subtomo in self.inputSubtomos1.get() if subtomo.getTsId() == tsId ]
            subtomos2 = [subtomo.clone() for subtomo in self.inputSubtomos2.get() if subtomo.getTsId() == tsId ]
            self.inST1dict[tsId] = subtomos1
            self.inST2dict[tsId] = subtomos2


    def consensusStep(self, tsId):
        #Introducir tu codigo
        # inputSubtomos1 = self.inputSubtomos1.get()
        # inputSubtomos2 = self.inputSubtomos2.get()

        # print(self.inST1dict.keys())

        tm1List, coords1 = self.getTMandCoordinates(self.inST1dict[tsId])
        tm2List, coords2 = self.getTMandCoordinates(self.inST2dict[tsId])

        # tm1List, coords1 = self.getTMandCoordinates(inputSubtomos1)
        # tm2List, coords2 = self.getTMandCoordinates(inputSubtomos2)

        threshold = self.threshold.get()
        maxdist = 2 # 2 pixels of error to be considered the same coordinate

        self.consensus = {}
        coodsInTsId = []
        for idx1, c1 in enumerate(coords1):
            c2, idx2 = self.findCoordInListOfCoords(c1, coords2, maxdist=maxdist)
            #print(idx2)
            if idx2:
                #print(idx2)
                tm1 = tm1List[idx1]
                tm2 = tm2List[idx2]
        
                doAgree, M = angular_consensus(tm1, tm2, threshold)
                if doAgree:
                    subtomo = self.inST1dict[tsId][idx1]
                    coodsInTsId.append(subtomo.getCoordinate3D())
        
        self.consensus[tsId] = coodsInTsId

    

    def findCoordInListOfCoords(self, inputCoord, listCoords, maxdist=2):
        matchCoord = None
        candidates = []
        idxCandidates = []
        candidatesCoords = []
        candidatesDist = []
        idx = None
        inputCoordArr = np.array(inputCoord)
        
        for idx, coord in enumerate(listCoords):
            dist = np.linalg.norm(inputCoordArr-np.array(coord))
            #print(inputCoordArr)
            #print(np.array(coord))
            #print(dist)
            #print('.-------.')
            #if idx >10:
            #    break
            if dist < maxdist:
                candidatesDist.append(dist)
                candidatesCoords.append(coord)
                idxCandidates.append(idx)
        #print('.......')
        #print(candidates)
        #print(idxCandidates)
        if len(idxCandidates)>0:
            print(candidatesDist)
            idx_aux = np.argmin(np.array(candidatesDist))
            #print(idx)
            matchCoord = candidatesCoords[idx_aux]
            # print(matchCoord)
            # print(inputCoord)
            # print('.......')
            idx = idxCandidates[idx_aux]

        return matchCoord, idx

    def getTMandCoordinates(self, inputSubtomos):
        tmList = []
        coordList = []
        for subtomo in inputSubtomos:
            tmList.append(subtomo.getTransform().getMatrix())
            coord = subtomo.getCoordinate3D()
            coordList.append([coord.getX(SCIPION), coord.getY(SCIPION), coord.getZ(SCIPION)])
        
        return tmList, coordList
        
    def createOutputStep(self, tsId: str):
        with self._lock:
            outCoords = self.createOutputSet()
            # The particle list is encoded in a .em file. Thus, it will be loaded and decoded.
            listcoords = self.consensus[tsId]
            for coord in listcoords:
                outCoords.append(coord)
            outCoords.write()
            self._store(outCoords)
    

    def createOutputSet(self):
        outCoords = getattr(self, OUTPUT_COORDINATES_NAME, None)
        if outCoords:
            outCoords.enableAppend()
        else:
            outCoords = SetOfCoordinates3D.create(self._getPath(), template="coordinates%s")
            outCoords.copyInfo(self.inputSubtomos1.get().getCoordinates3D())
            outCoords.setStreamState(Set.STREAM_OPEN)

            self._defineOutputs(**{OUTPUT_COORDINATES_NAME: outCoords})
            self._defineSourceRelation(self.inputSubtomos1, outCoords)

        return outCoords
    

    def closeOutputSet(self):
        self._closeOutputSet()
        outSubtomos = getattr(self, OUTPUT_COORDINATES_NAME, None)
        if outSubtomos.getSize() == 0:
            raise Exception("No particles were consensued!")
    
    # --------------------------- INFO functions -----------------------------------
    def _validate(self):
        errors = []

        return errors

    def _summary(self):
        """ Summarize what the protocol has done"""
        summary = []
        return summary

    def _methods(self):
        methods = []

        return methods
